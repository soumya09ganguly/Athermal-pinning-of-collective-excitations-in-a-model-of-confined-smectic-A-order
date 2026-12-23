#!/usr/bin/env python3
"""Independent checks of selected static FK states and finite-library selection.

No production physics, hull, fitting, or minimization functions are imported.
This audit checks selected coordinates and signed saved eigenpairs; it does not
repeat the 23k-file parent audit, diagonalize every Hessian, prove that supplied
eigenpairs are lowest, or certify a global minimum in an unsearched sector.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
from decimal import Decimal, localcontext
import hashlib
import io
import json
import math
from pathlib import Path
import time

import numpy as np


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _d(value):
    return Decimal(str(value))


def _e(row):
    return _d(row.get("energy_decimal", row["energy"]))


def _check(checks, name, passed, value=None, tolerance=None, detail=""):
    item = {"name": name, "passed": bool(passed)}
    if value is not None:
        item["value"] = float(value)
    if tolerance is not None:
        item["tolerance"] = float(tolerance)
    if detail:
        item["detail"] = detail
    checks.append(item)


def independent_fields(u, j, g):
    """Bond-by-bond Decimal elastic energy and scalar-libm substrate/forces.

    Decimal.from_float represents the supplied binary coordinates exactly.
    Trigonometric calls remain ordinary double precision, independently routed
    through Python's math library rather than the production NumPy expression.
    """
    with localcontext() as context:
        context.prec = 75
        n = len(u)
        represented = [Decimal.from_float(float(x)) for x in u]
        differences = [represented[(i+1)%n]-represented[i]+(j if i == n-1 else 0)
                       for i in range(n)]
        phases = [float(x)-round(float(x)) for x in u]
        spring = sum((x*x/2 for x in differences), Decimal(0))
        coupling = Decimal.from_float(float(g))
        substrate = sum((2*coupling*Decimal.from_float(math.sin(math.pi*p))**2
                         for p in phases), Decimal(0))
        force = [float(differences[i])-float(differences[i-1])
                 -2*math.pi*g*math.sin(2*math.pi*phases[i]) for i in range(n)]
        energy = spring+substrate
        return {"energy_decimal": str(energy), "energy": float(energy),
                "max_force": max(abs(x) for x in force),
                "min_bond": float(min(1+x for x in differences)),
                "winding_error": float(sum(differences, Decimal(0))-j)}


def independent_mode_residual(u, g, values, vectors):
    """Accumulate every spring edge explicitly, including both N=2 springs."""
    n = len(u)
    values = np.asarray(values, dtype=float)
    vectors = np.asarray(vectors, dtype=float)
    if (values.ndim != 1 or vectors.shape != (n, len(values))
            or not np.all(np.isfinite(values)) or not np.all(np.isfinite(vectors))):
        raise ValueError("invalid saved mode data")
    applied = np.zeros_like(vectors)
    curvature = []
    for i in range(n):
        k = (i+1)%n
        edge = vectors[i]-vectors[k]
        applied[i] += edge
        applied[k] -= edge
        q = 4*math.pi*math.pi*g*math.cos(2*math.pi*(u[i]-round(u[i])))
        curvature.append(q)
        applied[i] += q*vectors[i]
    residuals = np.linalg.norm(applied-vectors*values, axis=0)
    scale = max(1., max(abs(2+x)+2 for x in curvature))
    return {"residual_max": float(np.max(residuals)),
            "scaled_residual": float(np.max(residuals)/scale),
            "orthogonality": float(np.max(abs(vectors.T@vectors-np.eye(len(values))))),
            "operator_scale_bound": scale, "lambda_min": float(values[0]),
            "ordered": bool(np.all(np.diff(values) >= 0)), "mode_count": len(values)}


def _gkey(g):
    return format(float(g), ".12g")


def _line_minimum(rows, delta, plus_budget=False):
    return min(_e(r)+( _d(r.get("energy_resolution", 0)) if plus_budget else 0)
               -int(r["j"])*delta for r in rows)


def _coverage_audit(rows, group, records, checks):
    """Use all pairwise upper-line intersections, independently of hull code."""
    n, lo, hi = int(group["N"]), _d(group["delta_min"]), _d(group["delta_max"])
    gid = group["group_id"]
    upper = [{"j": int(r["j"]), "c": _e(r)+_d(r.get("energy_resolution", 0))}
             for r in rows if int(r["j"]) > 0]
    upper.append({"j": 0, "c": Decimal(0)})
    probes = {lo, hi}
    for index, a in enumerate(upper):
        for b in upper[index+1:]:
            if a["j"] != b["j"]:
                point = (b["c"]-a["c"])/(b["j"]-a["j"])
                if lo < point < hi:
                    probes.add(point)
    incumbent = [(delta, min(r["c"]-r["j"]*delta for r in upper)) for delta in probes]
    end = int(2*n*hi)
    statuses = {int(r["j"]): r for r in records}
    present = {int(r["j"]) for r in rows}
    _check(checks, f"{gid}:coverage_enumeration", set(statuses) == set(range(end+1)),
           detail="all integer nonnegative sectors through floor(2*N*delta_max)")
    for j in range(end+1):
        entry = statuses.get(j)
        if entry is None:
            continue
        lower = Decimal(j*j)/(2*n)
        margin = min(lower-j*delta-value for delta, value in incumbent)
        expected = ("calculated" if j in present else "excluded_by_quadratic_bound"
                    if margin > 0 else "missing_potential_competitor")
        _check(checks, f"{gid}:coverage_j{j}", entry["status"] == expected,
               detail="independent all-pair intersection test of exact spring lower bound")
        if entry["status"] == "excluded_by_quadratic_bound":
            _check(checks, f"{gid}:excluded_margin_j{j}", margin > 0,
                   value=margin, tolerance=0,
                   detail="strictly positive margin required; empirical incumbent budgets remain conditional")
    # Remote positive j and all negative j lose against the exact locked trial.
    remote = end+1
    remote_margin = Decimal(remote*remote)/(2*n)-hi*remote
    _check(checks, f"{gid}:remote_positive_bound", remote_margin > 0,
           value=remote_margin, tolerance=0)


def audit(out, source_project=None):
    tick = time.perf_counter()
    out = Path(out).resolve()
    if source_project is None:
        cfg = json.loads((out/"config_resolved.json").read_text())
        source_project = cfg.get("source_project", out.parents[1])
    source_project = Path(source_project).resolve()
    data = json.loads((out/"analysis_summary.json").read_text())
    sectors = data["sectors"]
    checks, state_records, mode_records = [], [], []
    grouped = defaultdict(list)
    original = json.loads((out/"imported_library/summary.json").read_text())
    import_manifest = json.loads((out/"imported_library/manifest.json").read_text())
    raw_import_checks = list(csv.DictReader((out/"imported_library/checks.csv").open()))
    passed_import = sum(row["passed"].lower() in ("true", "1") for row in raw_import_checks)
    _check(checks, "import_original_attempt_count", original["attempt_count"] == 3867,
           value=original["attempt_count"], tolerance=3867)
    _check(checks, "import_original_sector_count", original["sector_count"] == 206,
           value=original["sector_count"], tolerance=206)
    _check(checks, "import_check_table_count", len(raw_import_checks) == original["check_count"] == 27687,
           value=len(raw_import_checks), tolerance=27687)
    _check(checks, "import_check_table_passes", passed_import == len(raw_import_checks)
           and original["failed_check_count"] == 0,
           value=passed_import, tolerance=len(raw_import_checks))
    expected_checks_hash = import_manifest["artifacts_sha256"]["checks.csv"]
    _check(checks, "import_archived_check_table_hash", digest(out/"imported_library/checks.csv") == expected_checks_hash)
    global_table = list(csv.DictReader((out/"tables/sector_energies.csv").open()))
    table_by_id = {r["sector_id"]: r for r in global_table}
    _check(checks, "global_sector_table_unique_count", len(table_by_id) == len(global_table) == len(sectors))
    mode_hashes = {}
    with localcontext() as context:
        context.prec = 75
        for row in sectors:
            ident = row["sector_id"]
            n, j, g = int(row["N"]), int(row["j"]), float(row["g"])
            _check(checks, ident+":physical_cell_length", int(row["M"]) == n+j and n+j > 0)
            grouped[(n, _gkey(g))].append(row)
            path = out/row["state_path"]
            raw = path.read_bytes()
            _check(checks, ident+":selected_state_hash", hashlib.sha256(raw).hexdigest() == row["state_sha256"])
            points = list(csv.DictReader(io.StringIO(raw.decode("utf-8"))))
            _check(checks, ident+":coordinate_indices", len(points) == n
                   and [int(p["index"]) for p in points] == list(range(n)))
            u = [float(p["u"]) for p in points]
            if not all(math.isfinite(x) for x in u):
                raise ValueError("nonfinite selected coordinate: "+ident)
            fields = independent_fields(u, j, g)
            error = abs(_d(fields["energy_decimal"])-_e(row))
            arithmetic = 64*np.finfo(float).eps*abs(fields["energy"])
            allowance = max(float(row["energy_resolution"]), arithmetic, 1e-30)
            _check(checks, ident+":independent_energy", error <= _d(allowance), error, allowance)
            force_error = abs(fields["max_force"]-float(row["max_force"]))
            _check(checks, ident+":independent_force", force_error <= 5e-13, force_error, 5e-13)
            _check(checks, ident+":force_stationarity", fields["max_force"] <= 1e-10,
                   fields["max_force"], 1e-10)
            _check(checks, ident+":positive_bonds", fields["min_bond"] > 0,
                   fields["min_bond"], 0)
            _check(checks, ident+":winding", abs(fields["winding_error"]) <= 1e-25,
                   abs(fields["winding_error"]), 1e-25)
            _check(checks, ident+":quadratic_lower_bound", _e(row)+_d(row["energy_resolution"])
                   >= Decimal(j*j)/(2*n))
            tab = table_by_id.get(ident, {})
            _check(checks, ident+":global_table_consistency", bool(tab)
                   and tab["state_sha256"] == row["state_sha256"]
                   and _d(tab["energy_decimal"]) == _e(row)
                   and int(tab["j"]) == j and int(tab["N"]) == n
                   and float(tab["g"]) == g)
            state_records.append({"sector_id": ident, "energy_difference": float(error),
                "max_force": fields["max_force"], "min_bond": fields["min_bond"],
                "state_sha256": row["state_sha256"]})
            if row["source_campaign"] == "analytic_commensurate_reference":
                predicted = 4*math.pi*math.pi*g
                _check(checks, ident+":analytic_commensurate_lambda",
                       abs(predicted-float(row["lambda_min"])) <= 1e-14,
                       abs(predicted-float(row["lambda_min"])), 1e-14)
                continue
            if row["source_campaign"].startswith("stage02"):
                mode_path = (source_project/row["source_state_path"]).parent/"lowest_modes.npz"
                expected = import_manifest["verified_inputs_sha256"].get(str(mode_path))
                _check(checks, ident+":original_mode_hash", expected is not None and digest(mode_path) == expected)
            else:
                mode_path = path.parent/"lowest_modes.npz"
            raw_result_path = mode_path.parent/"result.json"
            raw_result = json.loads(raw_result_path.read_text())
            _check(checks, ident+":raw_result_sector_parameters", int(raw_result["N"]) == n
                   and int(raw_result["j"]) == j and int(raw_result["M"]) == n+j
                   and float(raw_result["g"]) == g and float(raw_result["delta"]) == 0.)
            mode_hashes[str(mode_path)] = digest(mode_path)
            with np.load(mode_path, allow_pickle=False) as modes:
                record = independent_mode_residual(u, g, modes["eigenvalues"], modes["eigenvectors"])
            _check(checks, ident+":signed_mode_residual", record["scaled_residual"] <= 5e-12,
                   record["scaled_residual"], 5e-12)
            _check(checks, ident+":mode_orthogonality", record["orthogonality"] <= 5e-12,
                   record["orthogonality"], 5e-12)
            _check(checks, ident+":mode_ordering", record["ordered"])
            _check(checks, ident+":signed_lambda_matches_table",
                   record["lambda_min"] == float(row["lambda_min"]))
            threshold = max(1e-9, 10*record["residual_max"],
                32*np.finfo(float).eps*n*record["operator_scale_bound"])
            classification = ("unstable" if record["lambda_min"] < -threshold else
                              "positive_curvature" if record["lambda_min"] > threshold else "soft_unresolved")
            _check(checks, ident+":classification", classification == row["stability"])
            mode_records.append({"sector_id": ident, **record})
        envelope = data["envelope"]
        for group in envelope["summary"]["groups"]:
            n, gkey = int(group["N"]), _gkey(group["g"])
            rows = [r for r in grouped[(n, gkey)] if int(r["j"]) >= 0]
            lo, hi = _d(group["delta_min"]), _d(group["delta_max"])
            gid = group["group_id"]
            intervals = [r for r in envelope["intervals"] if r["group_id"] == gid]
            # Fixed dense probes plus all exact interval interiors/boundaries.
            probes = {lo+(hi-lo)*k/400 for k in range(401)}
            for interval in intervals:
                left, right = _d(interval["delta_lo_decimal"]), _d(interval["delta_hi_decimal"])
                probes.update((left, right, (left+right)/2))
            failures = []
            for delta in sorted(probes):
                brute = _line_minimum(rows, delta)
                active = [r for r in intervals if _d(r["delta_lo_decimal"]) <= delta
                          <= _d(r["delta_hi_decimal"])]
                if not active:
                    failures.append(str(delta)+":no selected interval")
                    continue
                from_intervals = min(_d(r["energy_decimal"])-int(r["j"])*delta for r in active)
                if abs(from_intervals-brute) > Decimal("1e-60"):
                    failures.append(str(delta)+":line minimum differs")
            _check(checks, gid+":brute_force_grid", not failures,
                   value=len(failures), tolerance=0, detail="401 fixed probes plus all nominal interval boundaries/interiors")
            records = [r for r in envelope["coverage"] if r["group_id"] == gid]
            _coverage_audit(rows, group, records, checks)
            threshold_rows = [r for r in envelope["thresholds"] if r["group_id"] == gid]
            if threshold_rows:
                c0 = next(_e(r) for r in rows if int(r["j"]) == 0)
                first = min((_e(r)-c0)/int(r["j"]) for r in rows if int(r["j"]) > 0)
                observed = _d(threshold_rows[0]["delta_c_decimal"])
                _check(checks, gid+":first_entry_ratio", abs(first-observed) < Decimal("1e-60"),
                       abs(first-observed), 1e-60)
    failed = [c for c in checks if not c["passed"]]
    result = {"schema_version": 1, "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "passed" if not failed else "failed", "all_pass": not failed,
        "checks": checks, "checks_total": len(checks), "checks_passed": len(checks)-len(failed),
        "failed": failed, "selected_sector_count": len(sectors),
        "selected_mode_sets": len(mode_records), "original_import_check_count": len(raw_import_checks),
        "state_diagnostics": state_records, "mode_diagnostics": mode_records,
        "mode_files_sha256": mode_hashes,
        "inputs_sha256": {"analysis_summary.json": digest(out/"analysis_summary.json"),
            "tables/sector_energies.csv": digest(out/"tables/sector_energies.csv"),
            "imported_library/manifest.json": digest(out/"imported_library/manifest.json")},
        "audit_source_sha256": digest(__file__), "wall_seconds": time.perf_counter()-tick,
        "scope": "independent selected-coordinate physics, signed-mode operator checks, line selection, and coverage checks",
        "limitations": ["No repeat diagonalization or proof that saved modes are the complete lowest eigenspace.",
            "No global minimum certificate for within-sector multistart searches.",
            "Numerical/adjacent-size allowances remain empirical; no rigorous probability or confidence interpretation.",
            "Original 27687 import checks are verified from their archived table and manifest, not rerun."]}
    target = out/"validation/independent_audit.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--source-project", type=Path)
    args = parser.parse_args()
    result = audit(args.out, args.source_project)
    print(json.dumps({key: result[key] for key in ("status", "checks_total", "checks_passed",
                                                  "selected_sector_count", "selected_mode_sets", "wall_seconds")}, indent=2))
    if not result["all_pass"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
