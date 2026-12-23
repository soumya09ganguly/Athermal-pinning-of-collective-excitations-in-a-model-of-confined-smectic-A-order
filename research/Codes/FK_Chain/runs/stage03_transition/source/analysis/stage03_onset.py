"""Resolved classical dilute-onset benchmarks for static FK sector energies.

The fitted object is interaction energy per positive defect, not an assumed
critical power law.  Fits use common point sets and retain every exclusion.
Neither approximation quality nor its residuals establishes a universal
exponent, independent statistical observations, or a phason property.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path

import numpy as np

from stage03_spatial import discrete_tail_length


def _decimal_energy(row):
    value = row.get("energy_decimal")
    result = Decimal(str(row["energy"] if value in (None, "") else value))
    if not result.is_finite():
        raise ValueError("energy must be finite")
    return result


def _epsilon(row):
    value = Decimal(str(row.get("energy_resolution", 0)))
    if not value.is_finite() or value < 0:
        raise ValueError("energy_resolution must be finite and nonnegative")
    return value


def _gkey(g):
    return format(float(g), ".12g")


def _isolated_reference(rows, g):
    """Use measured j=1 states, with an explicit adjacent-size allowance.

    A difference between the two largest sufficiently isolated rings is added
    to the largest-ring numerical budget.  This is an empirical convergence
    allowance, not a bound on the infinite-size energy or missing minima.
    """
    xi = discrete_tail_length(g)
    isolated = sorted((row for row in rows if int(row["j"]) == 1
                       and int(row["N"]) >= 20*xi), key=lambda row: int(row["N"]))
    if not isolated:
        return {"g": g, "status": "no_sufficiently_isolated_j1_state",
                "xi_reference": xi, "available_sizes": []}
    reference = isolated[-1]
    energy, budget = _decimal_energy(reference), _epsilon(reference)
    prior = isolated[-2] if len(isolated) >= 2 else None
    size_difference = abs(energy-_decimal_energy(prior)) if prior else Decimal(0)
    numerical_pair_budget = budget+_epsilon(prior) if prior else None
    allowance = budget+size_difference
    return {"g": g, "status": "two_or_more_isolated_sizes" if prior else "single_isolated_size_only",
            "xi_reference": xi, "N_reference": int(reference["N"]),
            "E_s": float(energy), "E_s_decimal": str(energy),
            "energy_resolution": float(allowance), "energy_resolution_decimal": str(allowance),
            "largest_ring_numerical_budget": float(budget),
            "adjacent_size_energy_difference": float(size_difference),
            "adjacent_size_pair_budget": float(numerical_pair_budget) if prior else None,
            "adjacent_size_difference_resolved": bool(size_difference > numerical_pair_budget) if prior else None,
            "prior_N": int(prior["N"]) if prior else None,
            "available_sizes": [int(row["N"]) for row in isolated],
            "reference_attempt_id": reference.get("attempt_id"),
            "reference_sector_id": reference.get("sector_id"),
            "reference_state_sha256": reference.get("state_sha256"),
            "reference_is_analytic_continuum_energy": False,
            "allowance_note": "largest-ring empirical numerical budget plus adjacent isolated-size change; not a rigorous infinite-size bound"}


def _regression(x, y):
    """Centered two-parameter least squares with an explicit spread check."""
    x, y = np.asarray(x, dtype=float), np.asarray(y, dtype=float)
    centered = x-np.mean(x)
    spread = float(np.linalg.norm(centered))
    if len(x) < 5 or spread <= 1e-9*max(1.0, float(np.linalg.norm(x))):
        raise ValueError("insufficient independent density span")
    slope = float(np.dot(centered, y-np.mean(y))/np.dot(centered, centered))
    intercept = float(np.mean(y)-slope*np.mean(x))
    return intercept, slope


def inverse_log_density(delta_excess, amplitude, xi):
    """Invert the dilute benchmark by bisection, without discarding log terms.

    c(s)=E_s*s+A*s*exp[-1/(xi*s)] gives
    (delta-E_s)/A=(1+x)*exp(-x), x=1/(xi*s).
    This continuum equation is not a finite-chain crossing formula.
    """
    if not all(math.isfinite(v) for v in (delta_excess, amplitude, xi)) or amplitude <= 0 or xi <= 0:
        raise ValueError("finite positive amplitude and xi are required")
    if delta_excess == 0:
        return 0.0
    if delta_excess < 0 or delta_excess >= amplitude:
        raise ValueError("require 0 < delta_excess < amplitude for a positive finite density")
    target = math.log(delta_excess)-math.log(amplitude)
    left, right = 0.0, max(2.0, -2*target+2)
    while math.log1p(right)-right > target:
        right *= 2
    for _ in range(120):
        middle = (left+right)/2
        if math.log1p(middle)-middle > target:
            left = middle
        else:
            right = middle
    return 1/(xi*((left+right)/2))


def finite_model_crossing(n, j_before, j_after, isolated_energy, amplitude, xi):
    """Exact finite differences of the benchmark C_j, including j=0.

    The linear isolated contribution is removed algebraically before taking a
    difference; cancellation of two large j*E_s numbers is avoided.
    """
    if n < 2 or not (0 <= j_before < j_after) or amplitude <= 0 or xi <= 0:
        raise ValueError("invalid finite-branch model crossing inputs")
    def interaction(j):
        return amplitude*j*math.exp(-n/(xi*j)) if j else 0.0
    excess = (interaction(j_after)-interaction(j_before))/(j_after-j_before)
    return {"delta": isolated_energy+excess, "delta_excess": excess}


def _fit_window(points, n, g, xi_reference, reference, cutoff, signal_cutoff):
    base = {"N": n, "g": g, "separation_cutoff_xi": cutoff,
            "signal_to_budget_cutoff": signal_cutoff, "xi_reference": xi_reference,
            "reference_N": reference.get("N_reference"), "E_s": reference.get("E_s"),
            "E_s_resolution": reference.get("energy_resolution"),
            "fit_interpretation": "finite-window interaction-energy benchmark; no universal critical exponent inference"}
    eligible = [p for p in points if not p.get("local_branch_excluded", False)
                and p["interaction_excess"] > 0
                and p["interaction_excess"] > signal_cutoff*p["interaction_budget"]
                and p["spacing_over_xi"] >= cutoff]
    if len(eligible) < 5:
        return [{**base, "model": "all", "status": "fewer_than_five_resolved_points",
                 "point_count": len(eligible), "j_values": [p["j"] for p in eligible]}]
    eligible = sorted(eligible, key=lambda p: p["s"])
    s = np.array([p["s"] for p in eligible])
    log_y = np.log([p["interaction_excess"] for p in eligible])
    inverse_density = 1/s
    shared = {**base, "point_count": len(eligible),
              "j_values": [p["j"] for p in eligible],
              "sector_ids": [p["sector_id"] for p in eligible],
              "s_values": s.tolist(), "physical_density_values": [p["physical_density"] for p in eligible],
              "s_min": float(s[0]), "s_max": float(s[-1]),
              "log_y": log_y.tolist(), "same_window_comparison": True,
              "log_budget_ratios": [math.log(p["interaction_excess"]/p["interaction_budget"])
                                    if p["interaction_budget"] > 0 else None for p in eligible]}
    # The same data are used for all three descriptions.  The fixed-xi model
    # has one fitted parameter; the others have two, so RMS is descriptive.
    fixed_intercept = float(np.mean(log_y+inverse_density/xi_reference))
    specifications = [("exponential_fixed_xi", fixed_intercept, -1/xi_reference, inverse_density, 1)]
    try:
        intercept, slope = _regression(inverse_density, log_y)
        specifications.append(("exponential_fitted_xi", intercept, slope, inverse_density, 2))
        intercept, slope = _regression(np.log(s), log_y)
        specifications.append(("power_interaction_energy", intercept, slope, np.log(s), 2))
    except ValueError:
        return [{**shared, "model": "all", "status": "insufficient_density_span"}]
    fits = []
    for model, intercept, slope, x, parameter_count in specifications:
        if abs(intercept) > 700 or (model.startswith("exponential") and slope >= 0):
            fits.append({**shared, "model": model, "status": "unphysical_or_unresolved_fit"})
            continue
        prediction = intercept+slope*x
        residual = log_y-prediction
        fitted_xi = -1/slope if model.startswith("exponential") else None
        fits.append({**shared, "model": model, "status": "resolved",
                     "amplitude": math.exp(intercept), "log_amplitude": intercept,
                     "slope": slope, "xi_fit": fitted_xi,
                     "relative_xi_difference": fitted_xi/xi_reference-1 if fitted_xi else None,
                     "power_energy_exponent": slope if model == "power_interaction_energy" else None,
                     "power_exponent_is_critical_exponent": False,
                     "fitted_parameter_count": parameter_count,
                     "log_prediction": prediction.tolist(), "log_residual": residual.tolist(),
                     "log_residual_rms": float(np.sqrt(np.mean(residual**2))),
                     "log_residual_max": float(np.max(np.abs(residual))),
                     "residuals_are_statistical_errors": False})
    return fits


def _write_csv(path, rows):
    if not rows:
        path.write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows({key: json.dumps(value, separators=(",", ":"), allow_nan=False)
                          if isinstance(value, (dict, list)) else value
                          for key, value in row.items()} for row in rows)


def analyze_onset(sectors, envelope, out=None):
    """Test resolved exponential interactions without imposing a density power law.

    Canonical sectors need N,j,g,energy[,energy_decimal],energy_resolution and
    provenance identifiers. Envelope crossing records use j_before,j_after,
    delta[,delta_decimal],delta_resolution,N,g. JSON/CSV outputs are optional.
    """
    rows_by_g, groups = defaultdict(list), defaultdict(dict)
    for supplied in sectors:
        row = dict(supplied)
        n, j, g = int(row["N"]), int(row["j"]), float(row["g"])
        if n < 2 or n+j <= 0 or not math.isfinite(g) or g < 0:
            raise ValueError("invalid sector parameters")
        _decimal_energy(row); _epsilon(row)
        group = groups[(n, _gkey(g))]
        if j not in group or _decimal_energy(row) < _decimal_energy(group[j]):
            group[j] = row
    for (n, key), by_j in groups.items():
        rows_by_g[key].extend(by_j.values())
    result = {"fits": [], "data": [], "checks": [], "references": [], "residuals": [],
              "crossing_predictions": [], "curves": [], "equation_of_state_curves": [],
              "summary": {}, "plots": {}}
    references = {}
    with localcontext() as context:
        context.prec = 70
        for key, rows in sorted(rows_by_g.items()):
            if float(key) > 0:
                reference = _isolated_reference(rows, float(key))
                references[key] = reference
                result["references"].append(reference)
        for (n, key), by_j in sorted(groups.items()):
            g = float(key)
            reference = references.get(key)
            points = []
            for j, row in sorted(by_j.items()):
                if j < 2:
                    continue
                base = {"N": n, "j": j, "g": g, "s": j/n,
                        "L_over_b": n+j, "physical_density": j/(n+j),
                        "sector_id": row.get("sector_id", f"N{n}_j{j}_g{key}"),
                        "attempt_id": row.get("attempt_id"), "state_sha256": row.get("state_sha256"),
                        "energy_decimal": str(_decimal_energy(row)),
                        "sector_energy_resolution": float(_epsilon(row)),
                        "interaction_excess": None, "interaction_budget": None,
                        "spacing_over_xi": None, "exclusion_reasons": [],
                        "local_branch_excluded": False, "local_discrete_curvature": None,
                        "local_curvature_budget": None}
                if g == 0:
                    base["exclusion_reasons"] = ["free_chain_has_no_locked_exponential_tail"]
                elif not reference or "E_s" not in reference:
                    base["exclusion_reasons"] = ["missing_isolated_energy_reference"]
                else:
                    xi = reference["xi_reference"]
                    excess_d = (_decimal_energy(row)-Decimal(j)*Decimal(reference["E_s_decimal"]))/j
                    budget_d = _epsilon(row)/j+Decimal(reference["energy_resolution_decimal"])
                    excess, budget = float(excess_d), float(budget_d)
                    base.update(interaction_excess=excess, interaction_excess_decimal=str(excess_d),
                                interaction_budget=budget, interaction_budget_decimal=str(budget_d),
                                signal_to_budget=excess/budget if budget > 0 else None,
                                spacing_over_xi=n/(j*xi), xi_reference=xi,
                                E_s=reference["E_s"], reference_N=reference["N_reference"])
                    if reference["status"] == "single_isolated_size_only":
                        base["exclusion_reasons"].append("isolated_reference_lacks_size_comparison")
                    if excess <= 0:
                        base["exclusion_reasons"].append("nonpositive_or_unrepresented_interaction")
                    elif excess <= 20*budget:
                        base["exclusion_reasons"].append("interaction_not_20_times_empirical_budget")
                    if n/(j*xi) < 4:
                        base["exclusion_reasons"].append("spacing_less_than_4_tail_lengths")
                    if j-1 in by_j and j+1 in by_j:
                        previous, following = by_j[j-1], by_j[j+1]
                        curvature = _decimal_energy(following)-2*_decimal_energy(row)+_decimal_energy(previous)
                        curvature_budget = _epsilon(following)+2*_epsilon(row)+_epsilon(previous)
                        base.update(local_discrete_curvature=float(curvature), local_curvature_budget=float(curvature_budget))
                        if abs(curvature) <= 20*curvature_budget:
                            base["exclusion_reasons"].append("local_branch_difference_unresolved")
                            base["local_branch_excluded"] = True
                        elif curvature < 0:
                            base["exclusion_reasons"].append("locally_nonconvex_energy_triplet")
                            base["local_branch_excluded"] = True
                    if reference["status"] != "single_isolated_size_only":
                        points.append(base)
                base["eligible_base_window"] = not base["exclusion_reasons"]
                result["data"].append(base)
            if not reference or "E_s" not in reference or reference["status"] == "single_isolated_size_only":
                continue
            for cutoff in (4.0, 5.0, 6.0):
                for signal_cutoff in (20.0, 100.0):
                    fits = _fit_window(points, n, g, reference["xi_reference"], reference, cutoff, signal_cutoff)
                    for fit in fits:
                        fit["fit_id"] = f"N{n}_g{key}_sep{cutoff:g}_snr{signal_cutoff:g}_{fit['model']}"
                        result["fits"].append(fit)
                        if fit["status"] != "resolved":
                            continue
                        result["checks"].append({"name": "onset_fit_resolved_common_window",
                            "passed": fit["point_count"] >= 5,
                            "fit_id": fit["fit_id"], "point_count": fit["point_count"],
                            "note": "model residual magnitude is reported, never required to equal numerical precision"})
                        for index, charge in enumerate(fit["j_values"]):
                            result["residuals"].append({"fit_id": fit["fit_id"], "N": n, "g": g,
                                "model": fit["model"], "j": charge, "s": fit["s_values"][index],
                                "log_interaction": fit["log_y"][index],
                                "log_prediction": fit["log_prediction"][index],
                                "log_residual": fit["log_residual"][index]})
                        if not fit["model"].startswith("exponential"):
                            continue
                        selected_js = set(fit["j_values"])
                        for crossing in envelope.get("crossings", []):
                            if int(crossing["N"]) != n or _gkey(crossing["g"]) != key:
                                continue
                            j0, j1 = int(crossing["j_before"]), int(crossing["j_after"])
                            if j0 not in selected_js or j1 not in selected_js:
                                continue
                            predicted = finite_model_crossing(n, j0, j1, reference["E_s"],
                                                              fit["amplitude"], fit["xi_fit"])
                            observed_d = Decimal(str(crossing.get("delta_decimal", crossing["delta"])))
                            observed_excess = float(observed_d-Decimal(reference["E_s_decimal"]))
                            residual = predicted["delta_excess"]-observed_excess
                            combined_budget = float(crossing.get("delta_resolution", 0))+reference["energy_resolution"]
                            result["crossing_predictions"].append({
                                "fit_id": fit["fit_id"], "N": n, "g": g,
                                "j_before": j0, "j_after": j1,
                                "measured_delta": float(observed_d), "measured_delta_excess": observed_excess,
                                "predicted_delta": predicted["delta"],
                                "predicted_delta_excess": predicted["delta_excess"],
                                "delta_residual": residual,
                                "measured_delta_resolution": float(crossing.get("delta_resolution", 0)),
                                "reference_energy_resolution": reference["energy_resolution"],
                                "measurement_plus_reference_budget": combined_budget,
                                "within_measurement_reference_budget": abs(residual) <= combined_budget,
                                "model_fit_uncertainty_included": False,
                                "prediction_method": "exact finite difference of fitted C_j, not continuum derivative"})
                        # Only show the continuum equation of state over this
                        # fit's density interval; no extrapolated zero-gap claim.
                        sampled_s = np.geomspace(fit["s_min"], fit["s_max"], 80)
                        x = 1/(fit["xi_fit"]*sampled_s)
                        log_excess = fit["log_amplitude"]+np.log1p(x)-x
                        excess = np.exp(log_excess)
                        inverted = np.array([inverse_log_density(float(value), fit["amplitude"], fit["xi_fit"])
                                             for value in excess])
                        relative = float(np.max(np.abs(inverted/sampled_s-1)))
                        result["checks"].append({"name": "inverse_log_equation_rootfinding",
                            "fit_id": fit["fit_id"], "passed": relative < 1e-11,
                            "observed": relative, "tolerance": 1e-11})
                        result["equation_of_state_curves"].append({"fit_id": fit["fit_id"], "N": n, "g": g,
                            "model": fit["model"], "delta_excess": excess.tolist(),
                            "s": inverted.tolist(), "E_s": reference["E_s"],
                            "equation": "delta-E_s=A*(1+1/(xi*s))*exp(-1/(xi*s))",
                            "scope": "continuum benchmark within the fitted density window; finite-chain crossings are separate"})

    resolved = [fit for fit in result["fits"] if fit["status"] == "resolved"]
    excluded = Counter(reason for row in result["data"] for reason in row["exclusion_reasons"])
    largest_by_g = {key: max(n for n, k in groups if k == key) for key in rows_by_g}
    largest_fitted_by_g = {key: max(fit["N"] for fit in resolved if _gkey(fit["g"]) == key)
                           for key in rows_by_g if any(_gkey(fit["g"]) == key for fit in resolved)}
    stability = []
    for key in sorted(rows_by_g):
        if key not in largest_fitted_by_g:
            continue
        for model in ("exponential_fixed_xi", "exponential_fitted_xi", "power_interaction_energy"):
            chosen = [fit for fit in resolved if _gkey(fit["g"]) == key
                      and fit["N"] == largest_fitted_by_g[key] and fit["model"] == model]
            if not chosen:
                continue
            stability.append({"g": float(key), "N": largest_fitted_by_g[key], "model": model,
                "resolved_windows": len(chosen),
                "amplitude_min": min(fit["amplitude"] for fit in chosen),
                "amplitude_max": max(fit["amplitude"] for fit in chosen),
                "xi_fit_min": min((fit["xi_fit"] for fit in chosen if fit["xi_fit"]), default=None),
                "xi_fit_max": max((fit["xi_fit"] for fit in chosen if fit["xi_fit"]), default=None),
                "power_energy_exponent_min": min((fit["power_energy_exponent"] for fit in chosen
                                                    if fit["power_energy_exponent"] is not None), default=None),
                "power_energy_exponent_max": max((fit["power_energy_exponent"] for fit in chosen
                                                    if fit["power_energy_exponent"] is not None), default=None),
                "rms_log_residual_min": min(fit["log_residual_rms"] for fit in chosen),
                "rms_log_residual_max": max(fit["log_residual_rms"] for fit in chosen),
                "spread_is_statistical_confidence_interval": False})
    # A compact representative set matches the existing report's energy-fit
    # plotting schema. All strengths/sizes/windows remain in fits and residuals.
    if largest_fitted_by_g:
        preferred_key = min(largest_fitted_by_g, key=float)
        preferred_n = largest_fitted_by_g[preferred_key]
        candidate_windows = [fit for fit in resolved if _gkey(fit["g"]) == preferred_key
                             and fit["N"] == preferred_n and fit["model"] == "exponential_fixed_xi"]
        if candidate_windows:
            preferred_window = max(candidate_windows, key=lambda fit: (fit["separation_cutoff_xi"], fit["signal_to_budget_cutoff"]))
            for fit in resolved:
                if (_gkey(fit["g"]) != preferred_key or fit["N"] != preferred_n
                        or fit["separation_cutoff_xi"] != preferred_window["separation_cutoff_xi"]
                        or fit["signal_to_budget_cutoff"] != preferred_window["signal_to_budget_cutoff"]):
                    continue
                result["curves"].append({"fit_id": fit["fit_id"], "N": preferred_n, "g": float(preferred_key),
                    "model": fit["model"], "s": fit["s_values"],
                    "interaction": np.exp(fit["log_y"]).tolist(),
                    "prediction": np.exp(fit["log_prediction"]).tolist(),
                    "log_residual": fit["log_residual"],
                    "label": fit["model"].replace("_", " ")+f" ({fit['fitted_parameter_count']} fit parameters)",
                    "scope": "same physical-density window for all descriptions; descriptive residuals, no universal-exponent inference"})
    result["summary"] = {
        "sector_data_count": len(result["data"]), "resolved_fit_count": len(resolved),
        "fit_status_counts": dict(Counter(fit["status"] for fit in result["fits"])),
        "exclusion_reason_counts": dict(excluded), "largest_N_by_g": largest_by_g,
        "largest_fitted_N_by_g": largest_fitted_by_g,
        "largest_size_window_stability": stability,
        "all_checks_passed": all(row["passed"] for row in result["checks"]),
        "scope": "resolved finite-window classical dilute-interaction benchmarks; no universal critical exponent or phason conclusion",
        "fit_comparison_note": "same point sets; one parameter for fixed-xi exponential and two for fitted-xi exponential/power; RMS is descriptive, not independent-sample inference",
        "resolution_note": "empirical input and adjacent-size allowances; not rigorous bounds or statistical error bars"}
    result["note"] = ("Resolved finite-window exponential-interaction fits and a competing power-energy description use identical points. "
                      "The fixed-xi model has one fitted parameter; the other descriptions have two. "
                      "No universal density exponent is inferred, and continuum onset curves are distinct from exact finite-branch crossing predictions.") if resolved else (
                      "No onset fit passed the independent-isolated-reference, resolution, separation and five-point gates. "
                      "No asymptotic onset law or exponent is assigned.")
    result["plots"] = {"interaction_rows": "data", "residual_arrays": "fits",
                       "continuum_equation_curves": "equation_of_state_curves", "finite_branch_predictions": "crossing_predictions",
                       "preferred_size_by_g": largest_fitted_by_g,
                       "x_interaction": "1/(xi_reference*s)", "y_interaction": "log(interaction_excess)",
                       "x_onset": "delta_excess=delta-E_s", "y_onset": "s=j/N"}
    json.dumps(result, allow_nan=False)
    if out is not None:
        out = Path(out)
        out.mkdir(parents=True, exist_ok=True)
        (out/"onset_analysis.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        for key, name in (("fits", "fit_windows"), ("data", "interaction_excess"),
                          ("residuals", "fit_residuals"),
                          ("references", "isolated_energy_references"),
                          ("crossing_predictions", "fit_crossing_predictions"), ("checks", "onset_checks")):
            _write_csv(out/f"{name}.csv", result[key])
    return result
