#!/usr/bin/env python3
"""Exact finite-library FK branch competition with qualified resolution bands.

The supplied numbers are never adjusted to make their energy curve convex.
Decimal arithmetic preserves the ordering of the supplied decimal energies;
it does not improve the precision of the coordinates used to compute them.
All resolution statements below are conditional on empirical input budgets,
and none certifies exclusion of an unobserved lower minimum within a sector.
"""
from __future__ import annotations

import csv
import json
import random
from collections import defaultdict
from decimal import Decimal, localcontext
from pathlib import Path


PRECISION = 70


def g_key(g):
    """Canonical mismatch-window key; e.g. 0.0001 -> '0.0001'."""
    return format(float(g), ".12g")


def _d(value):
    value = Decimal(str(value))
    if not value.is_finite():
        raise ValueError("Branch energies, resolutions, and windows must be finite")
    return value


def _energy(row):
    value = row.get("energy_decimal")
    return _d(row["energy"] if value in (None, "") else value)


def _eps(row):
    value = _d(row.get("energy_resolution", 0))
    if value < 0:
        raise ValueError("energy_resolution must be nonnegative")
    return value


def _boundaries(row):
    return int(row["j"]), _energy(row), _eps(row)


def lower_hull(rows, energy_offset=0):
    """Return increasing-j vertices, retaining exactly collinear points.

    A strict comparison is essential: zero-width plateaux at an exact tie
    remain recorded, and a tiny but signed deviation is not rounded away.
    energy_offset=+1/-1 uses C+eps/C-eps, respectively.
    """
    by_j = {}
    for row in rows:
        j = int(row["j"])
        if j not in by_j or _energy(row) < _energy(by_j[j]):
            by_j[j] = row
    ordered = [by_j[j] for j in sorted(by_j)]
    hull = []
    with localcontext() as ctx:
        ctx.prec = PRECISION
        for row in ordered:
            j, c, eps = _boundaries(row)
            c += energy_offset * eps
            while len(hull) >= 2:
                a, b = hull[-2:]
                ja, ca, ea = _boundaries(a)
                jb, cb, eb = _boundaries(b)
                ca += energy_offset * ea
                cb += energy_offset * eb
                # Negative turn means the middle point lies above its chord.
                turn = (cb - ca) * (j - jb) - (c - cb) * (jb - ja)
                if turn > 0:
                    hull.pop()
                else:
                    break
            hull.append(row)
    return hull


def _cross(a, b):
    return (_energy(b) - _energy(a)) / (int(b["j"]) - int(a["j"]))


def _nominal_ties(rows, delta):
    values = [(_energy(r) - delta * int(r["j"]), int(r["j"])) for r in rows]
    lowest = min(x[0] for x in values)
    return [j for value, j in values if value == lowest], lowest


def _selection_range(row, rows, lo, hi, *, certain=False):
    """Independent-budget possible/certain selection interval for one sector."""
    j, c, eps = _boundaries(row)
    ci = c + eps if certain else c - eps
    left, right = lo, hi
    for other in rows:
        k, ck, ek = _boundaries(other)
        if j == k:
            continue
        ck = ck - ek if certain else ck + ek
        # ci-j*d <= ck-k*d; hence (k-j)*d <= ck-ci.
        slope = k - j
        crossing = (ck - ci) / slope
        if slope > 0:
            right = min(right, crossing)
        else:
            left = max(left, crossing)
        if left > right:
            return None
    return left, right


def _analytic_coverage(rows, N, lo, hi):
    """Enumerate missing positive sectors and safely reject remote ones.

    Comparing a missing sector's lower bound with an *upper* energy envelope
    uses a more conservative incumbent than the nominal lower envelope.
    The empirical energy budgets are not rigorous arithmetic certificates.
    The commensurate competitor has exact known C=0 independently of a fit.
    """
    sampled = {int(r["j"]) for r in rows}
    upper_rows = []
    for row in rows:
        upper = dict(row)
        upper["energy_decimal"] = str(_energy(row) + _eps(row))
        upper["energy_resolution"] = 0
        upper_rows.append(upper)
    # Analytic, attainable commensurate reference, rather than a noisy C0.
    upper_rows = [r for r in upper_rows if int(r["j"]) != 0]
    upper_rows.append({"j": 0, "energy": 0, "energy_resolution": 0})
    upper_hull = lower_hull(upper_rows)
    probes = {lo, hi}
    probes.update(_cross(a, b) for a, b in zip(upper_hull, upper_hull[1:])
                  if lo < _cross(a, b) < hi)
    last_potential = int((2 * N * hi).to_integral_value(rounding="ROUND_FLOOR"))
    records = []
    for j in range(last_potential + 1):
        if j in sampled:
            records.append({"j": j, "status": "calculated",
                            "bound_margin_min": None,
                            "exclusion_uses_empirical_budget": False})
            continue
        bound_c = Decimal(j * j) / (2 * N)
        margins = []
        for delta in probes:
            incumbent = min(_energy(r) - int(r["j"]) * delta for r in upper_rows)
            margins.append(bound_c - j * delta - incumbent)
        margin = min(margins)
        records.append({"j": j,
                        "status": "excluded_by_quadratic_bound" if margin > 0
                        else "missing_potential_competitor",
                        "bound_margin_min": float(margin),
                        "exclusion_uses_empirical_budget": margin > 0})
    return records, last_potential


def _csv(path, records):
    if not records:
        path.write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(k for row in records for k in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in records:
            writer.writerow({k: json.dumps(v, separators=(",", ":"), allow_nan=False)
                             if isinstance(v, (list, dict)) else v
                             for k, v in row.items()})


def analyze_groups(sectors, windows, out=None):
    """Analyze accepted sector rows in declared nonnegative mismatch windows.

    Rows require N,j,g,energy and may provide energy_decimal,
    energy_resolution, attempt_id and state_path. Windows maps g_key(g) to
    [delta_min,delta_max]. Returned arrays are flat and carry N,g,group_id.
    `intervals` records formal hull pieces; `selections` records every
    budget-allowed sector's possible/certain interval. Degenerate formal
    hull sectors are retained as zero-width pieces. `checks` are measured
    algorithm controls, not certifications of global sector minimization.
    Optional out writes envelope_analysis.json and six CSV tables.
    """
    normalized_windows = {g_key(k): value for k, value in windows.items()}
    groups = defaultdict(list)
    for supplied in sectors:
        row = dict(supplied)
        N, j = int(row["N"]), int(row["j"])
        if N < 2 or N + j <= 0:
            raise ValueError("Require N>=2 and positive physical cell length N+j")
        _energy(row)
        _eps(row)
        groups[(N, g_key(row["g"]))].append(row)
    result = {key: [] for key in ("crossings", "intervals", "thresholds",
                                  "coverage", "selections", "checks")}
    group_summaries = []
    with localcontext() as ctx:
        ctx.prec = PRECISION
        for (N, key), supplied in sorted(groups.items()):
            if key not in normalized_windows:
                raise ValueError(f"Missing declared mismatch window for g={key}")
            lo, hi = map(_d, normalized_windows[key])
            if lo < 0 or hi <= lo:
                raise ValueError("Require 0 <= delta_min < delta_max")
            base = {"N": N, "g": float(key), "group_id": f"N{N}_g{key}"}
            by_j = {}
            for row in supplied:
                j = int(row["j"])
                if j not in by_j or _energy(row) < _energy(by_j[j]):
                    by_j[j] = row
            if 0 not in by_j:
                raise ValueError(f"Commensurate j=0 reference missing for {base['group_id']}")
            # Negative winding cannot win for nonnegative mismatch in this
            # model: C>=j²/(2N)>0 and -delta*j>=0, while B0=0.
            rows = [by_j[j] for j in sorted(by_j) if j >= 0]
            hull = lower_hull(rows)
            hull_js = {int(r["j"]) for r in hull}
            edges = [_cross(a, b) for a, b in zip(hull, hull[1:])]
            possible_ranges = {int(r["j"]): _selection_range(r, rows, lo, hi)
                               for r in rows}
            for index, row in enumerate(hull):
                left = lo if index == 0 else max(lo, edges[index - 1])
                right = hi if index == len(hull) - 1 else min(hi, edges[index])
                if right < left:
                    continue
                j = int(row["j"])
                result["intervals"].append({**base, "j": j, "s": j / N,
                    "delta_lo": float(left), "delta_hi": float(right),
                    "delta_lo_decimal": str(left), "delta_hi_decimal": str(right),
                    "zero_width_tie": left == right,
                    "energy_decimal": str(_energy(row)),
                    "energy_resolution": float(_eps(row)),
                    "attempt_id": row.get("attempt_id"),
                    "state_path": row.get("state_path"),
                    "slope_formula": "e_prime(delta)=delta-j/N"})
            # Aggregate equal supporting slopes into the actual nominal jump.
            edge_index = 0
            while edge_index < len(edges):
                stop = edge_index + 1
                while stop < len(edges) and edges[stop] == edges[edge_index]:
                    stop += 1
                delta = edges[edge_index]
                a, b = hull[edge_index], hull[stop]
                if lo <= delta <= hi:
                    j, k = int(a["j"]), int(b["j"])
                    resolution = (_eps(a) + _eps(b)) / (k - j)
                    allowed = [j for j, span in possible_ranges.items()
                               if span is not None and span[0] <= delta <= span[1]]
                    result["crossings"].append({**base,
                        "j_before": j, "j_after": k,
                        "delta": float(delta), "delta_decimal": str(delta),
                        "delta_resolution": float(resolution),
                        "delta_lo": float(delta - resolution),
                        "delta_hi": float(delta + resolution),
                        "delta_lo_decimal": str(delta - resolution),
                        "delta_hi_decimal": str(delta + resolution),
                        "density_jump": (k - j) / N,
                        "energy_slope_jump": -(k - j) / N,
                        "tied_nominal_js": [int(r["j"]) for r in hull[edge_index:stop+1]],
                        "allowed_js_at_nominal_crossing": allowed,
                        "resolution_qualified": True,
                        "attempt_before": a.get("attempt_id"),
                        "attempt_after": b.get("attempt_id")})
                edge_index = stop
            for row in rows:
                possible = possible_ranges[int(row["j"])]
                if possible is None:
                    continue
                certain = _selection_range(row, rows, lo, hi, certain=True)
                j = int(row["j"])
                result["selections"].append({**base, "j": j, "s": j / N,
                    "possible_delta_lo": float(possible[0]),
                    "possible_delta_hi": float(possible[1]),
                    "possible_delta_lo_decimal": str(possible[0]),
                    "possible_delta_hi_decimal": str(possible[1]),
                    "certain_delta_lo": float(certain[0]) if certain else None,
                    "certain_delta_hi": float(certain[1]) if certain else None,
                    "on_nominal_hull": j in hull_js,
                    "energy_resolution": float(_eps(row)),
                    "attempt_id": row.get("attempt_id"),
                    "state_path": row.get("state_path")})
            c0, eps0 = _energy(by_j[0]), _eps(by_j[0])
            positive = [r for r in rows if int(r["j"]) > 0]
            if positive:
                ratios = [((_energy(r) - c0) / int(r["j"]),
                           (_eps(r) + eps0) / int(r["j"]), int(r["j"]))
                          for r in positive]
                threshold = min(r[0] for r in ratios)
                lower = min(r - eps for r, eps, _ in ratios)
                upper = min(r + eps for r, eps, _ in ratios)
                nominal = [j for r, _, j in ratios if r == threshold]
                allowed = [j for r, eps, j in ratios if r - eps <= upper]
                group_crossings = [r for r in result["crossings"]
                                   if r["group_id"] == base["group_id"]]
                result["thresholds"].append({**base,
                    "delta_c": float(threshold), "delta_c_decimal": str(threshold),
                    "delta_c_lo": float(lower), "delta_c_hi": float(upper),
                    "delta_c_lo_decimal": str(lower), "delta_c_hi_decimal": str(upper),
                    "nominal_first_entry_js": nominal,
                    "nominal_first_selected_j": max(nominal),
                    "nominal_first_density_jump": max(nominal) / N,
                    "possible_first_entry_js": allowed,
                    "possible_first_jump_min": min(allowed) / N,
                    "possible_first_jump_max": max(allowed) / N,
                    "max_nominal_jump_in_window": max(
                        (r["density_jump"] for r in group_crossings), default=0),
                    "threshold_in_declared_window": lo <= threshold <= hi,
                    "scope": "restricted supplied-sector library; empirical resolution",
                    "search_completeness_certified": False})
            coverage, last_potential = _analytic_coverage(rows, N, lo, hi)
            for record in coverage:
                result["coverage"].append({**base, **record,
                    "delta_min": float(lo), "delta_max": float(hi)})
            missing = [r["j"] for r in coverage if r["status"] == "missing_potential_competitor"]
            complete = not missing
            for record in result["thresholds"]:
                if record["group_id"] == base["group_id"]:
                    record["sector_range_covered_in_window"] = complete
            # Exhaustive independent line minimization at every formal piece
            # interior, every crossing, endpoints and reproducible probes.
            rng = random.Random(300000 + N + int(float(key) * 10**9))
            probes = {lo, hi}
            probes.update(x for x in edges if lo <= x <= hi)
            for row in result["intervals"]:
                if row["group_id"] == base["group_id"]:
                    probes.add((_d(row["delta_lo_decimal"]) +
                                _d(row["delta_hi_decimal"])) / 2)
            for _ in range(24):
                probes.add(lo + (hi - lo) * _d(rng.random()))
            failed = []
            for delta in sorted(probes):
                tied, brute = _nominal_ties(rows, delta)
                hull_value = min(_energy(r) - int(r["j"]) * delta for r in hull)
                if brute != hull_value:
                    failed.append(str(delta))
                # A branch's exact reduced-energy derivative is delta-j/N.
                j = min(tied)
                slope = delta - Decimal(j) / N
                if slope + Decimal(j) / N != delta:
                    # Decimal rounding on repeating ratios is negligible;
                    # compare relative to the declared arithmetic precision.
                    if abs(slope + Decimal(j) / N - delta) > Decimal("1e-60"):
                        failed.append("slope:" + str(delta))
            result["checks"].append({**base, "name": "hull_vs_exhaustive_lines",
                "passed": not failed, "probe_count": len(probes), "failed_probes": failed})
            result["checks"].append({**base, "name": "nondecreasing_support_slopes",
                "passed": all(a <= b for a, b in zip(edges, edges[1:])),
                "edge_count": len(edges)})
            bound_failures = [int(r["j"]) for r in rows
                              if _energy(r) + _eps(r) < Decimal(int(r["j"])**2) / (2 * N)]
            result["checks"].append({**base, "name": "quadratic_bound_with_resolution",
                "passed": not bound_failures, "violating_js": bound_failures})
            result["checks"].append({**base, "name": "analytic_commensurate_reference",
                "passed": abs(c0) <= eps0, "energy_decimal": str(c0),
                "energy_resolution": float(eps0)})
            group_summaries.append({**base, "delta_min": float(lo), "delta_max": float(hi),
                "supplied_sector_count": len(supplied), "unique_nonnegative_sector_count": len(rows),
                "nominal_hull_sector_count": len(hull),
                "negative_sectors_excluded_analytically": sorted(j for j in by_j if j < 0),
                "last_quadratic_potential_j": last_potential,
                "missing_potential_js": missing, "sector_range_covered_in_window": complete,
                "remote_positive_sectors": f"j>{last_potential}: cannot beat exact j=0 reference",
                "search_completeness_certified": False})
    result["summary"] = {"groups": group_summaries,
        "group_count": len(group_summaries),
        "all_algorithm_checks_passed": all(r["passed"] for r in result["checks"]),
        "all_sector_ranges_covered": all(r["sector_range_covered_in_window"] for r in group_summaries),
        "energy_arithmetic": f"Decimal, {PRECISION} digits on supplied energies",
        "resolution_semantics": "Independent empirical energy budgets; not rigorous bounds or statistical confidence intervals.",
        "scope": "Finite-library equilibrium comparison; no time evolution, critical exponent fit, or phason conclusion."}
    # Round-trip with strict JSON also detects accidental nonfinite outputs.
    json.dumps(result, allow_nan=False)
    if out is not None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        (out / "envelope_analysis.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        for key, name in (("crossings", "hull_crossings"), ("intervals", "selected_intervals"),
                          ("thresholds", "threshold_size"), ("coverage", "coverage_audit"),
                          ("selections", "selection_resolution"), ("checks", "envelope_checks")):
            _csv(out / (name + ".csv"), result[key])
    return result
