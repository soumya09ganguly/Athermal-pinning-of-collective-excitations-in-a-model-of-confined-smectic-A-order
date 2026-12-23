"""Static spatial diagnostics for audited fixed-winding FK configurations.

All lengths are stated explicitly: particle-index distance and physical x/b
distance differ.  A deterministic ground-state profile or static Green function
is not a thermal connected correlation function.  None of these diagnostics
assigns wave vectors to Hessian modes or establishes a phason gap.
"""
from __future__ import annotations

import csv
import hashlib
import math
from pathlib import Path

import numpy as np

from stage02_physics import diagnostics, evaluate, twisted_shift


def sector_identifier(sector):
    """Use an imported identifier when present; otherwise encode exact inputs."""
    if sector.get("sector_id"):
        return str(sector["sector_id"])
    g = format(float(sector["g"]), ".17g").replace(".", "d").replace("-", "m")
    return f"N{int(sector['N'])}_j{int(sector['j'])}_g{g}"


def discrete_tail_length(g):
    """Decay length in particle-index units of the locked linear recurrence.

    acosh(1+2*pi**2*g) == 2*asinh(pi*sqrt(g)); the latter is stable at small g.
    """
    if not math.isfinite(g) or g <= 0:
        raise ValueError("a finite positive g is required for exponential decay")
    return 1.0 / (2.0 * math.asinh(math.pi * math.sqrt(g)))


def independent_crossings(u, j):
    """Half-open level-bin count, independent of stage02's vertex logic.

    Signed bin differences telescope even for nonmonotone profiles.  At a
    half-level touch, this convention can produce cancelling coincident events;
    stage02's ambiguity flag is therefore used before comparing absolute counts.
    """
    u = np.asarray(u, dtype=float)
    events = []
    signed_bin_sum = 0
    # Compute all bins from the original represented coordinates before adding
    # winding. In float64, (.5-roundoff)+j can round to the half level exactly,
    # changing its bin and spuriously adding a second crossing at the seam.
    extended = u.astype(np.longdouble)
    half = np.longdouble(.5)
    bins_at_vertices = [int(np.floor(value+half)) for value in extended]
    for i, a in enumerate(extended):
        b = extended[i + 1] if i + 1 < len(u) else extended[0] + np.longdouble(j)
        left = bins_at_vertices[i]
        right = bins_at_vertices[i+1] if i+1 < len(u) else bins_at_vertices[0]+j
        signed_bin_sum += right - left
        if b == a:
            continue
        sign = 1 if b > a else -1
        bins = range(left, right) if sign > 0 else range(right, left)
        for level_bin in bins:
            level = level_bin + .5
            center = float((i + (np.longdouble(level) - a) / (b - a)) % len(u)) % len(u)
            events.append({"center_index": float(center), "level": float(level),
                           "sign": sign})
    events.sort(key=lambda row: (row["center_index"], row["sign"]))
    return {"events": events, "net": int(signed_bin_sum)}


def cyclic_gaps(centers, period):
    """Positive-order cyclic gaps; their sum is independently checked by caller."""
    centers = np.sort(np.mod(np.asarray(centers, dtype=float), period))
    if not len(centers):
        return np.array([], dtype=float)
    return np.diff(np.r_[centers, centers[0] + period])


def cyclic_center_error(first, second, period):
    """Bidirectional nearest-center error on a ring, including the seam.

    Absolute counts are checked separately.  Comparing sorted coordinates
    directly would incorrectly separate centers at 0 and period-roundoff.
    """
    first, second = np.asarray(first), np.asarray(second)
    if len(first) != len(second):
        raise ValueError("center lists must have matching absolute counts")
    if not len(first):
        return 0.0
    difference = np.abs((first[:, None]-second[None, :]+period/2) % period-period/2)
    return float(max(np.max(np.min(difference, axis=0)), np.max(np.min(difference, axis=1))))


def cyclic_autocorrelation(strain):
    """C(r)=N^-1 sum_n (d_n-mean d)(d_(n+r)-mean d).

    The inverse FFT already contains its 1/N transform normalization.  A second
    division by N is needed for the spatial average in this definition.
    """
    strain = np.asarray(strain, dtype=float)
    centered = strain - np.mean(strain)
    correlation = np.fft.ifft(np.abs(np.fft.fft(centered))**2).real / len(strain)
    lags = np.unique(np.r_[np.arange(min(8, len(strain))), len(strain)//2, len(strain)-1])
    direct = np.array([np.dot(centered, np.roll(centered, -int(r))) / len(strain)
                       for r in lags])
    error = float(np.max(np.abs(correlation[lags] - direct)))
    scale = max(1.0, float(np.max(np.abs(correlation))))
    return {"correlation": correlation, "lags_checked": lags, "direct": direct,
            "max_direct_error": error, "tolerance": 64*np.finfo(float).eps*scale,
            "variance": float(correlation[0])}


def repetition_diagnostics(u, j, tolerance=1e-7):
    """Separate the arithmetic candidate cell from measured coordinate repetition."""
    n = len(u)
    gcd = math.gcd(n, n+j)
    candidate_n, candidate_j = n//gcd, j//gcd
    residual = twisted_shift(u, j, candidate_n) - u - candidate_j
    measured_n, measured_error = n, 0.0
    # Every smaller compatible repeat must be an integer multiple of the
    # arithmetic candidate; enumerate only repetitions that divide this ring.
    for multiplier in range(1, gcd + 1):
        if gcd % multiplier:
            continue
        shift = candidate_n * multiplier
        difference = twisted_shift(u, j, shift) - u - candidate_j*multiplier
        error = float(np.max(np.abs(difference)))
        if error <= tolerance:
            measured_n, measured_error = shift, error
            break
    return {
        "gcd_N_M": gcd, "candidate_cell_N": candidate_n,
        "candidate_cell_M": (n+j)//gcd, "candidate_cell_j": candidate_j,
        "candidate_repeat_max_error": float(np.max(np.abs(residual))),
        "candidate_repeat_rms_error": float(np.linalg.norm(residual)/math.sqrt(n)),
        "candidate_test_nontrivial": candidate_n < n,
        "measured_repeat_N": measured_n,
        "measured_repeat_M": measured_n*(n+j)//n,
        "measured_repeat_max_error": measured_error,
        "repeat_coordinate_tolerance": tolerance,
        "repeat_note": "smallest compatible cell accepted at a stated coordinate tolerance; not an exact symmetry proof",
    }


def fit_isolated_tails(u, j, g, center, max_force, sector_id=""):
    """Fit small-amplitude isolated single-defect tails in index distance.

    Several amplitude windows and two conservative numerical floors are used.
    Their spread describes fit sensitivity, not a rigorous confidence interval.
    Finite-ring image overlap is excluded geometrically.  No fit is interpreted
    as a thermodynamic correlation length.
    """
    n = len(u)
    result = {"fits": [], "r": np.array([], dtype=float),
              "amplitude": np.array([], dtype=float), "side": np.array([], dtype=int),
              "floor": None, "xi_discrete": None, "status": "not_single_defect"}
    if abs(j) != 1 or g <= 0:
        return result
    xi = discrete_tail_length(g)
    result["xi_discrete"] = xi
    if n < 20*xi:
        result["status"] = "insufficient_separation_N_less_than_20_xi"
        return result
    alpha = 4*math.pi**2*g
    # This force-based floor is an explicitly heuristic tail-screening scale,
    # not a global bound in the presence of a soft translation mode.
    floor = max(512*np.finfo(float).eps*max(1.0, float(np.max(np.abs(u)))),
                32*float(max_force)/alpha)
    signed_distance = (np.arange(n)-center+n/2) % n - n/2
    distance = np.abs(signed_distance)
    amplitude = np.abs(np.asarray(u) - np.rint(u))
    side = np.where(signed_distance < 0, -1, 1)
    result.update(r=distance, amplitude=amplitude, side=side, floor=floor,
                  status="no_resolved_fit")
    image_limit = min(.40*n, n/2-4*xi)
    for direction in (-1, 1):
        for upper in (.08, .04, .02):
            for floor_multiplier in (1.0, 10.0):
                candidates = np.flatnonzero((side == direction)
                                             & (distance < image_limit) & (distance > xi))
                candidates = candidates[np.argsort(distance[candidates])]
                selected = []
                for index in candidates:
                    if amplitude[index] <= floor_multiplier*floor:
                        break  # stop at the first numerical floor; never resume in remote noise
                    if amplitude[index] >= upper:
                        if selected:
                            break  # an isolated decreasing tail cannot reenter its core window
                        continue
                    selected.append(index)
                selected = np.asarray(selected, dtype=int)
                x, y = distance[selected], np.log(amplitude[selected])
                row = {"sector_id": sector_id, "side": direction,
                       "amplitude_upper": upper, "amplitude_lower": floor_multiplier*floor,
                       "numerical_floor": floor, "floor_multiplier": floor_multiplier,
                       "image_distance_limit": image_limit, "sample_count": int(len(x)),
                       "xi_discrete": xi, "status": "insufficient_resolved_samples",
                       "xi_fit": None, "relative_xi_error": None,
                       "log_residual_rms": None, "log_residual_max": None,
                       "distance_min": float(np.min(x)) if len(x) else None,
                       "distance_max": float(np.max(x)) if len(x) else None}
                if len(x) >= 6 and np.ptp(x) >= 3*xi:
                    coefficients = np.polyfit(x, y, 1)
                    residual = y-np.polyval(coefficients, x)
                    if coefficients[0] < 0:
                        fitted = float(-1/coefficients[0])
                        row.update(status="resolved", xi_fit=fitted,
                                   relative_xi_error=abs(fitted/xi-1),
                                   log_slope=float(coefficients[0]),
                                   log_intercept=float(coefficients[1]),
                                   log_residual_rms=float(np.sqrt(np.mean(residual**2))),
                                   log_residual_max=float(np.max(np.abs(residual))))
                        result["status"] = "resolved"
                    else:
                        row["status"] = "nondecaying_samples"
                result["fits"].append(row)
    return result


def static_response_control(n, g):
    """Solve H eta=f for a unit point force about the locked state by FFT.

    This is a circulant linear solve, not assembly/inversion of a dense matrix.
    The periodic image-sum solution supplies an independent real-space control.
    """
    if type(n) is not int or n < 2 or not math.isfinite(g) or g <= 0:
        raise ValueError("static response requires integer N>=2 and positive finite g")
    alpha = 4*math.pi**2*g
    kappa = 1/discrete_tail_length(g)
    wave = 2*math.pi*np.arange(n)/n
    eigenvalues = alpha+4*np.sin(wave/2)**2
    forcing = np.zeros(n); forcing[0] = 1
    response = np.fft.ifft(np.fft.fft(forcing)/eigenvalues).real
    r = np.arange(n, dtype=float)
    analytic = ((np.exp(-kappa*r)+np.exp(-kappa*(n-r)))
                / (2*math.sinh(kappa)*(-math.expm1(-kappa*n))))
    applied = (alpha+2)*response-np.roll(response, 1)-np.roll(response, -1)
    residual = applied-forcing
    residual_max = float(np.max(np.abs(residual)))
    error = float(np.max(np.abs(response-analytic)))
    tolerance = 256*np.finfo(float).eps*max(1.0, float(np.max(np.abs(response))))*(alpha+4)
    return {"N": n, "g": g, "xi_discrete": 1/kappa, "response": response,
            "analytic": analytic, "distance": np.minimum(r, n-r), "force": forcing,
            "residual_max": residual_max, "analytic_max_error": error,
            "tolerance": tolerance,
            "interpretation": "deterministic locked-state static response, not a thermal correlation measurement"}


def _load_state(sector, out):
    path = Path(sector["state_path"])
    if not path.is_absolute():
        path = out/path
    data = path.read_bytes()
    actual_hash = hashlib.sha256(data).hexdigest()
    expected_hash = sector.get("state_sha256")
    if expected_hash and actual_hash != expected_hash:
        raise ValueError(f"state hash mismatch: {path}")
    with path.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != int(sector["N"]):
        raise ValueError(f"state N mismatch: {path}")
    if any("index" in row and int(row["index"]) != k for k, row in enumerate(rows)):
        raise ValueError(f"state index sequence mismatch: {path}")
    u = np.array([float(row["u"]) for row in rows])
    if not np.all(np.isfinite(u)):
        raise ValueError(f"nonfinite state: {path}")
    return u, actual_hash


def analyze_spatial(sectors, out):
    """Analyze canonical audited sectors and save compact plotting profiles.

    Inputs need N,j,g,energy,energy_resolution,attempt_id,state_path (relative to
    out or absolute),state_sha256.  Additional importer metadata is retained by
    the caller.  All returned objects are JSON serializable; arrays are in NPZs.
    """
    out = Path(out)
    profile_directory = out/"spatial_profiles"
    profile_directory.mkdir(parents=True, exist_ok=True)
    result = {"summary": [], "defects": [], "spacings": [], "tails": [],
              "checks": [], "profiles": {}, "response": [],
              "scope": "static deterministic configurations and response; no thermal-correlation or phason-gap inference"}

    def check(name, value, tolerance, sector_id, note=""):
        result["checks"].append({"name": name, "sector_id": sector_id,
                                 "passed": bool(abs(value) <= tolerance),
                                 "observed": float(value), "tolerance": float(tolerance), "note": note})

    response_pairs = set()
    for sector in sectors:
        n, j, g = int(sector["N"]), int(sector["j"]), float(sector["g"])
        sid = sector_identifier(sector)
        u, actual_hash = _load_state(sector, out)
        fields = diagnostics(u, j, g)
        numerical = evaluate(u, j, g)
        independent = independent_crossings(u, j)
        check("independent_signed_crossings_match_winding", independent["net"]-j, 0, sid)
        check("primary_signed_crossings_match_independent", fields["net_crossings"]-independent["net"], 0, sid,
              "half-level plateaus/touches remain separately flagged")
        unambiguous = not fields["defect_interpretation_ambiguous"]
        if unambiguous:
            check("independent_absolute_crossing_count", len(independent["events"])-len(fields["defects"]), 0, sid)
            if fields["defects"]:
                centers_a = np.sort(np.mod([d["center_index"] for d in fields["defects"]], n))
                centers_b = np.sort([d["center_index"] for d in independent["events"]])
                check("independent_crossing_centers", cyclic_center_error(centers_a, centers_b, n), 2e-11*max(1, n), sid)
        index_centers = [d["center_index"] for d in fields["defects"]]
        physical_centers = [d["center_x"] for d in fields["defects"]]
        index_gaps = cyclic_gaps(index_centers, n)
        physical_gaps = cyclic_gaps(physical_centers, n+j)
        for coordinate, gaps, period in (("index", index_gaps, n), ("physical", physical_gaps, n+j)):
            if len(gaps):
                check(f"{coordinate}_cyclic_gaps_sum", float(np.sum(gaps))-period,
                      128*np.finfo(float).eps*max(1, period, len(gaps)), sid,
                      "a cyclic partition identity, not an independent soliton-spacing prediction")
                for k, gap in enumerate(gaps):
                    result["spacings"].append({"sector_id": sid, "N": n, "j": j, "g": g,
                                               "coordinate": coordinate, "gap_index": k,
                                               "gap": float(gap), "period": period})
        for k, defect in enumerate(fields["defects"]):
            result["defects"].append({"sector_id": sid, "N": n, "j": j, "g": g,
                                       "defect_index": k, **defect})
        correlation = cyclic_autocorrelation(fields["bond_strain"])
        check("cyclic_autocorrelation_direct_vs_fft", correlation["max_direct_error"],
              correlation["tolerance"], sid)
        check("autocorrelation_zero_lag_variance", correlation["variance"]-float(np.var(fields["bond_strain"])),
              correlation["tolerance"], sid)
        repetition = repetition_diagnostics(u, j)
        check("primitive_repeat_independent_formula", repetition["candidate_repeat_max_error"]-fields["primitive_repeat_max_error"],
              64*np.finfo(float).eps*max(1, abs(j), float(np.max(np.abs(u)))), sid)
        clean_single_sign = unambiguous and fields["absolute_crossings"] == abs(j) and j != 0
        row = {"sector_id": sid, "N": n, "j": j, "g": g, "L_over_b": n+j,
               "s": j/n, "physical_density_j_over_L": j/(n+j),
               "attempt_id": sector.get("attempt_id"), "state_sha256": actual_hash,
               "energy": float(sector["energy"]),
               "energy_resolution": float(sector.get("energy_resolution", 0)),
               "max_force": numerical["max_force"], "min_bond": numerical["min_bond"],
               "net_crossings": fields["net_crossings"], "absolute_crossings": fields["absolute_crossings"],
               "positive_crossings": sum(d["sign"] > 0 for d in fields["defects"]),
               "negative_crossings": sum(d["sign"] < 0 for d in fields["defects"]),
               "crossing_ambiguous": not unambiguous, "clean_single_sign": clean_single_sign,
               "crossing_ambiguity_count": len(fields["crossing_ambiguities"]),
               "index_gap_mean": float(np.mean(index_gaps)) if len(index_gaps) else None,
               "index_gap_std": float(np.std(index_gaps)) if len(index_gaps) else None,
               "index_gap_cv": float(np.std(index_gaps)/np.mean(index_gaps)) if len(index_gaps) else None,
               "physical_gap_mean": float(np.mean(physical_gaps)) if len(physical_gaps) else None,
               "physical_gap_std": float(np.std(physical_gaps)) if len(physical_gaps) else None,
               "physical_gap_cv": float(np.std(physical_gaps)/np.mean(physical_gaps)) if len(physical_gaps) else None,
               "imposed_index_spacing_N_over_abs_j": n/abs(j) if j else None,
               "imposed_physical_spacing_L_over_abs_j": (n+j)/abs(j) if j else None,
               "spacing_note": "mean is fixed by crossing count and ring period; nonuniformity and profile shape are independently measured",
               "strain_variance": correlation["variance"], **repetition}
        tail = fit_isolated_tails(u, j, g, index_centers[0], numerical["max_force"], sid) if clean_single_sign and abs(j) == 1 else {
            "fits": [], "status": "not_clean_isolated_single_defect", "xi_discrete": None,
            "floor": None, "r": np.array([]), "amplitude": np.array([]), "side": np.array([])}
        resolved = [fit for fit in tail["fits"] if fit["status"] == "resolved"]
        row.update(tail_status=tail["status"], xi_discrete_index=tail["xi_discrete"],
                   tail_numerical_floor=tail["floor"], tail_fit_count=len(resolved),
                   xi_tail_fit_min=min((fit["xi_fit"] for fit in resolved), default=None),
                   xi_tail_fit_max=max((fit["xi_fit"] for fit in resolved), default=None),
                   xi_tail_fit_median=float(np.median([fit["xi_fit"] for fit in resolved])) if resolved else None)
        result["tails"].extend(tail["fits"])
        path = profile_directory/f"{sid}.npz"
        np.savez_compressed(path, u=u, index=np.arange(n), x=np.arange(n)+u,
                            bond=fields["bond"], bond_strain=fields["bond_strain"],
                            phase=fields["phase"], local_energy=fields["local_energy"],
                            autocorrelation=correlation["correlation"],
                            autocorrelation_lags_checked=correlation["lags_checked"],
                            autocorrelation_direct=correlation["direct"],
                            tail_r=tail["r"], tail_amplitude=tail["amplitude"], tail_side=tail["side"])
        result["profiles"][sid] = str(path.relative_to(out))
        row["profile_path"] = str(path.relative_to(out))
        result["summary"].append(row)
        if g > 0:
            response_pairs.add((n, g))

    for n, g in sorted(response_pairs):
        control = static_response_control(n, g)
        sid = f"locked_static_response_N{n}_g{g:.17g}"
        check("locked_static_response_linear_residual", control["residual_max"], control["tolerance"], sid)
        check("locked_static_response_periodic_exponential", control["analytic_max_error"], control["tolerance"], sid)
        path = profile_directory/f"{sid}.npz"
        np.savez_compressed(path, response=control["response"], analytic=control["analytic"],
                            distance=control["distance"], force=control["force"])
        result["response"].append({key: value for key, value in control.items()
                                   if key not in ("response", "analytic", "distance", "force")} |
                                  {"profile_path": str(path.relative_to(out)), "control_id": sid})
    return result
