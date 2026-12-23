"""Independent arbitrary-precision stationary-profile diagnostic.

This optional control restricts an even-N j=1 chain to the bond-centered
reflection u[N-1-i]=1-u[i]. It does not replace production C minimizations,
certify unrestricted global minima, or establish a phason property. Repeated
rational arrays derived from one cell are explicitly restricted diagnostics.
"""
from __future__ import annotations

import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import platform
import sys
import time


def _context(dps):
    if type(dps) is not int or dps < 40:
        raise ValueError("at least 40 decimal digits are required")
    try:
        import mpmath
    except ImportError as error:
        raise RuntimeError("Optional precision reference requires mpmath 1.3.0") from error
    mp = mpmath.mp.clone()
    mp.dps = dps
    return mp


def reflected_full(half):
    """Construct the entire unwrapped j=1 cell without floating projection."""
    return list(half)+[1-value for value in reversed(half)]


def full_gradient(u, g, mp):
    """Independent full twisted-ring gradient, using all N equations."""
    result = []
    for i, value in enumerate(u):
        previous = u[i-1] if i else u[-1]-1
        following = u[i+1] if i+1 < len(u) else u[0]+1
        phase = value-mp.nint(value)
        result.append(2*value-previous-following+2*mp.pi*g*mp.sin(2*mp.pi*phase))
    return result


def full_energy(u, g, mp):
    """Stable full-cell energy at zero mismatch, including the twisted seam."""
    terms = []
    for i, value in enumerate(u):
        following = u[i+1] if i+1 < len(u) else u[0]+1
        phase = value-mp.nint(value)
        terms.append((following-value)**2/2+2*g*mp.sin(mp.pi*phase)**2)
    return mp.fsum(terms)


def reduced_equations(half, g, mp):
    """Return half-chain force equations and their tridiagonal Jacobian.

    These equations are half the gradient of the full reflection-restricted
    energy, so their Jacobian is half its Hessian. N>=4 avoids the special
    one-variable N=2 formula. Off-diagonal entries are exactly -1.
    """
    if len(half) < 2:
        raise ValueError("reflection reference requires even N>=4")
    force, diagonal = [], []
    for i, value in enumerate(half):
        if i == 0:
            elastic = 3*value-half[1]
        elif i+1 == len(half):
            elastic = 3*value-half[i-1]-1
        else:
            elastic = 2*value-half[i-1]-half[i+1]
        phase = value-mp.nint(value)
        force.append(elastic+2*mp.pi*g*mp.sin(2*mp.pi*phase))
        diagonal.append((3 if i in (0, len(half)-1) else 2)
                        +4*mp.pi**2*g*mp.cos(2*mp.pi*phase))
    return force, diagonal


def tridiagonal_solve(diagonal, rhs, mp):
    """Thomas solve with unit negative off-diagonals and O(N) storage."""
    if len(diagonal) != len(rhs) or not diagonal:
        raise ValueError("matching nonempty diagonal and rhs required")
    upper, solution = [], []
    for i, (element, value) in enumerate(zip(diagonal, rhs)):
        pivot = element+(upper[i-1] if i else 0)
        if not mp.isfinite(pivot) or pivot == 0:
            raise ArithmeticError("zero/nonfinite tridiagonal Newton pivot")
        upper.append(-1/pivot if i+1 < len(diagonal) else mp.mpf(0))
        solution.append((value+(solution[i-1] if i else 0))/pivot)
    for i in range(len(solution)-2, -1, -1):
        solution[i] -= upper[i]*solution[i+1]
    return solution


def _decimal(mp, value):
    return mp.nstr(value, mp.dps, strip_zeros=False)


def solve_stationary(n, g, dps=80, max_iterations=80, initial_full=None):
    """Solve a finite reflection-centered stationary profile at fixed precision.

    Analytic continuum coordinates are only an initial guess. No continuum
    energy is imposed. Every final discrete full-chain equation is checked.
    """
    if type(n) is not int or n < 4 or n % 2:
        raise ValueError("require even integer N>=4")
    if type(max_iterations) is not int or max_iterations < 1:
        raise ValueError("max_iterations must be positive")
    mp = _context(dps)
    coupling = mp.mpf(str(g))
    if not mp.isfinite(coupling) or coupling <= 0:
        raise ValueError("positive finite g required; free chain is not this control")
    tick = time.perf_counter()
    half_n = n//2
    projection = mp.mpf(0)
    if initial_full is None:
        center = mp.mpf(n-1)/2
        continuum_xi = 1/(2*mp.pi*mp.sqrt(coupling))
        half = [2/mp.pi*mp.atan(mp.exp((i-center)/continuum_xi)) for i in range(half_n)]
        initial_source = "analytic_continuum_profile_only_as_newton_seed"
    else:
        if len(initial_full) != n:
            raise ValueError("initial full coordinates must match N")
        initial = [mp.mpf(str(value)) for value in initial_full]
        half = [(initial[i]+1-initial[n-1-i])/2 for i in range(half_n)]
        projection = max(abs(a-b) for a, b in zip(initial, reflected_full(half)))
        initial_source = "provided_coordinates_projected_to_explicit_reflection_restriction"
    tolerance = mp.power(10, -(dps-20))
    history = []
    converged = False
    termination = "iteration_limit"
    for iteration in range(max_iterations+1):
        force, diagonal = reduced_equations(half, coupling, mp)
        maximum = max(abs(value) for value in force)
        energy = full_energy(reflected_full(half), coupling, mp)
        item = {"iteration": iteration, "energy_decimal": _decimal(mp, energy),
                "reduced_max_force_decimal": _decimal(mp, maximum)}
        history.append(item)
        if maximum <= tolerance:
            converged = True
            termination = "force_converged"
            break
        if iteration == max_iterations:
            break
        step = tridiagonal_solve(diagonal, [-value for value in force], mp)
        # The Newton linear system is checked before accepting a nonlinear step.
        linear_residual = []
        for i in range(half_n):
            value = diagonal[i]*step[i]+force[i]
            if i:
                value -= step[i-1]
            if i+1 < half_n:
                value -= step[i+1]
            linear_residual.append(abs(value))
        item["newton_linear_residual_decimal"] = _decimal(mp, max(linear_residual))
        old_norm_squared = mp.fsum(value*value for value in force)
        scale = mp.mpf(1)
        accepted = False
        slack = 64*mp.eps*max(mp.mpf(1), abs(energy))
        for backtrack in range(80):
            trial = [value+scale*change for value, change in zip(half, step)]
            trial_force, _ = reduced_equations(trial, coupling, mp)
            trial_norm_squared = mp.fsum(value*value for value in trial_force)
            if trial_norm_squared <= (1-mp.mpf("0.0001")*scale)*old_norm_squared:
                trial_energy = full_energy(reflected_full(trial), coupling, mp)
                if trial_energy <= energy+slack:
                    half = trial
                    accepted = True
                    item.update(step_decimal=_decimal(mp, scale), backtracks=backtrack,
                                acceptance="force_decrease_with_energy_roundoff_slack" if trial_energy > energy
                                else "force_and_energy_decrease")
                    break
            scale /= 2
        if not accepted:
            termination = "line_search_failed"
            break
    full = reflected_full(half)
    full_force = full_gradient(full, coupling, mp)
    reduced_force, _ = reduced_equations(half, coupling, mp)
    independent_max = max(abs(value) for value in full_force)
    omitted_difference = max(abs(full_force[i]+full_force[n-1-i]) for i in range(half_n))
    primary_difference = max(abs(full_force[i]-reduced_force[i]) for i in range(half_n))
    energy = full_energy(full, coupling, mp)
    symmetry_error = max(abs(full[n-1-i]+full[i]-1) for i in range(half_n))
    rounding_allowance = 256*n*mp.eps
    all_full_forces_pass = independent_max <= tolerance+rounding_allowance
    converged = converged and all_full_forces_pass
    return {
        "N": n, "j": 1, "g_decimal": _decimal(mp, coupling), "g": float(coupling),
        "nominal_g_decimal_input": str(g),
        "float64_g_exact_decimal": str(Decimal.from_float(float(coupling))),
        "float64_g_hex": float(coupling).hex(),
        "coupling_note": "MP equations use the stated nominal decimal g; float64 metadata records the distinct represented C coupling. No C energy enters any MP subtraction.",
        "dps": dps, "converged": bool(converged), "termination": termination,
        "energy_decimal": _decimal(mp, energy), "max_force_decimal": _decimal(mp, independent_max),
        "force_target_decimal": _decimal(mp, tolerance),
        "reflection_error_decimal": _decimal(mp, symmetry_error),
        "reduced_full_difference_decimal": _decimal(mp, primary_difference),
        "omitted_force_antisymmetry_error_decimal": _decimal(mp, omitted_difference),
        "rounding_check_allowance_decimal": _decimal(mp, rounding_allowance),
        "full_force_check_passed": bool(all_full_forces_pass),
        "initial_source": initial_source, "initial_projection_max_decimal": _decimal(mp, projection),
        "coordinates_decimal": [_decimal(mp, value) for value in full], "history": history,
        "wall_seconds": time.perf_counter()-tick,
        "restriction": "even-N bond-centered reflection u[N-1-i]=1-u[i], j=1",
        "scope": "stationary discrete restricted profile; full forces checked, unrestricted stability/global minimality separate"}


def precision_pair(n, g, dps=80, max_iterations=80):
    """Independent seed solves at dps and twice dps, retaining both results."""
    low = solve_stationary(n, g, dps, max_iterations)
    high = solve_stationary(n, g, 2*dps, max_iterations)
    if not low["converged"] or not high["converged"]:
        raise RuntimeError(f"Precision control did not converge: N={n},g={g}")
    mp = _context(2*dps)
    difference = abs(mp.mpf(high["energy_decimal"])-mp.mpf(low["energy_decimal"]))
    low_mp = _context(dps)
    arithmetic = mp.mpf(_decimal(low_mp, 64*n*low_mp.eps))*max(1, abs(mp.mpf(high["energy_decimal"])))
    allowance = difference+arithmetic
    coordinates = max(abs(mp.mpf(a)-mp.mpf(b)) for a, b in
                      zip(low["coordinates_decimal"], high["coordinates_decimal"]))
    return {"N": n, "g": float(g), "dps": dps, "high_dps": 2*dps,
            "low": low, "high": high,
            "energy_precision_change_decimal": _decimal(mp, difference),
            "coordinate_precision_change_max_decimal": _decimal(mp, coordinates),
            "arithmetic_allowance_decimal": _decimal(mp, arithmetic),
            "energy_allowance_decimal": _decimal(mp, allowance),
            "allowance_note": "precision-doubling energy change plus conservative lower-precision summation scale; empirical, not a rigorous interval or missing-minima bound"}


def _write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(value, indent=2, allow_nan=False)+"\n", encoding="utf-8")


def _write_state(path, result):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["index", "u"])
        writer.writerows(enumerate(result["coordinates_decimal"]))


def run_reference_campaign(specifications, out, stability_backend="sparse_cpu", progress=False):
    """Run a separate arbitrary-precision diagnostic, never modifying C results.

    Each specification needs g,periods,reference_N,dps and optionally repeat_sizes.
    Existing output is rejected. The largest reference is finite; its energy is
    not presented as an exact infinite-size kink energy.
    """
    out = Path(out)
    if out.exists():
        raise FileExistsError(out)
    out.mkdir(parents=True)
    tick = time.perf_counter()
    import mpmath
    result = {"schema_version": 1, "specifications": specifications,
              "mpmath_version": mpmath.__version__, "cells": [], "interactions": [],
              "restricted_arrays": [], "checks": [],
              "python": sys.version, "platform": platform.platform(),
              "nominal_coupling_convention": "mpf(str(g)); the decimal g stated in each solution defines the independent MP problem",
              "scope": "independent precision diagnostic on explicitly reflection/repetition-restricted stationary branches; no replacement of production equilibrium library"}
    archive = out/"source"
    archive.mkdir()
    module_path = Path(__file__).resolve()
    test_path = module_path.parents[1]/"tests"/"test_stage03_precision_reference.py"
    for path in (module_path, test_path):
        if path.is_file():
            (archive/path.name).write_bytes(path.read_bytes())
    result["source_sha256"] = {path.name: hashlib.sha256(path.read_bytes()).hexdigest()
                               for path in sorted(archive.iterdir()) if path.is_file()}
    _write_json(out/"config.json", {"specifications": specifications,
                                  "stability_backend": stability_backend,
                                  "production_library_replaced": False})
    (out/"requirements-precision.txt").write_text("mpmath=="+mpmath.__version__+"\n", encoding="utf-8")
    for specification in specifications:
        g, digits = specification["g"], int(specification.get("dps", 80))
        periods = sorted(set(int(value) for value in specification["periods"]))
        reference_n = int(specification["reference_N"])
        if not periods or reference_n < 2*max(periods):
            raise ValueError("finite reference must be at least twice the largest tested period")
        pairs = {}
        for n in sorted(set(periods+[reference_n])):
            pair = precision_pair(n, g, digits)
            pairs[n] = pair
            name = f"g{g:.12g}_N{n}"
            folder = out/"cells"/name
            folder.mkdir(parents=True)
            for label in ("low", "high"):
                state = pair[label]
                _write_state(folder/f"state_{state['dps']}digits.csv", state)
                _write_json(folder/f"solution_{state['dps']}digits.json", state)
            summary = {key: value for key, value in pair.items() if key not in ("low", "high")}
            summary.update(energy_decimal=pair["high"]["energy_decimal"],
                           max_force_decimal=pair["high"]["max_force_decimal"],
                           nominal_g_decimal_input=pair["high"]["nominal_g_decimal_input"],
                           float64_g_exact_decimal=pair["high"]["float64_g_exact_decimal"],
                           profile_path=str((folder/f"state_{2*digits}digits.csv").relative_to(out)))
            if stability_backend:
                import numpy as np
                from hessian_backends import solve
                coordinates = np.array([float(value) for value in pair["high"]["coordinates_decimal"]])
                stability = solve(coordinates, 1, float(g), backend=stability_backend, k=8, guard=4,
                                  force_tolerance=1e-10)
                summary.update(float64_stability_status=stability["status"],
                               float64_stability_classification=stability["classification"],
                               float64_lambda_min=stability["lambda_min"],
                               float64_eigen_residual=float(stability["residual_max"]),
                               float64_stability_note="separate unrestricted full-Hessian screen after coordinate rounding; soft unresolved is not a certified zero")
                np.savez_compressed(folder/"float64_low_modes.npz", eigenvalues=stability["eigenvalues"],
                                    eigenvectors=stability["eigenvectors"])
                result["checks"].append({"name": "float64_full_hessian_screen", "cell": name,
                    "passed": stability["status"] == "ok" and stability["classification"] != "unstable",
                    "classification": stability["classification"]})
            result["cells"].append(summary)
            for label in ("low", "high"):
                state = pair[label]
                result["checks"].append({"name": "all_full_stationary_equations", "cell": name,
                    "dps": state["dps"], "passed": state["full_force_check_passed"],
                    "max_force_decimal": state["max_force_decimal"],
                    "force_target_decimal": state["force_target_decimal"]})
            if progress:
                print(f"Precision cell complete: g={g}, N={n}, digits={digits}/{2*digits}, full-force checks passed", flush=True)
        mp = _context(2*digits)
        coupling = mp.mpf(str(g))
        xi = 1/mp.acosh(1+2*mp.pi**2*coupling)
        reference = pairs[reference_n]
        reference_energy = mp.mpf(reference["high"]["energy_decimal"])
        for n in periods:
            pair = pairs[n]
            energy = mp.mpf(pair["high"]["energy_decimal"])
            excess = energy-reference_energy
            budget = mp.mpf(pair["energy_allowance_decimal"])+mp.mpf(reference["energy_allowance_decimal"])
            low_excess = mp.mpf(pair["low"]["energy_decimal"])-mp.mpf(reference["low"]["energy_decimal"])
            resolved = excess > 100*budget
            result["interactions"].append({"g": float(g), "period_N": n, "reference_N": reference_n,
                "energy_decimal": _decimal(mp, energy), "finite_reference_energy_decimal": _decimal(mp, reference_energy),
                "interaction_excess_decimal": _decimal(mp, excess), "interaction_budget_decimal": _decimal(mp, budget),
                "low_precision_interaction_decimal": _decimal(mp, low_excess),
                "precision_change_in_interaction_decimal": _decimal(mp, abs(excess-low_excess)),
                "positive_excess_resolved_100x_budget": bool(resolved),
                "signal_to_budget_decimal": _decimal(mp, excess/budget),
                "xi_discrete_decimal": _decimal(mp, xi), "period_over_xi": float(n/xi),
                "log_interaction_excess": float(mp.log(excess)) if excess > 0 else None,
                "log_scaled_exponential_amplitude": float(mp.log(excess)+n/xi) if excess > 0 else None,
                "interpretation": "excess relative to a finite larger-period restricted branch, not exact thermodynamic interaction energy"})
            for large_n in specification.get("repeat_sizes", []):
                if int(large_n) % n:
                    continue
                j = int(large_n)//n
                result["restricted_arrays"].append({"N": int(large_n), "j": j, "g": float(g),
                    "primitive_N": n, "L_over_b": int(large_n)+j,
                    "energy_decimal": _decimal(mp, j*energy),
                    "energy_allowance_decimal": _decimal(mp, j*mp.mpf(pair["energy_allowance_decimal"])),
                    "scope": "explicit periodic repetition C_Nj=j*E_p; not independently minimized large cell or certified global minimum"})
    result["wall_seconds"] = time.perf_counter()-tick
    result["all_checks_passed"] = all(check["passed"] for check in result["checks"])
    result["production_library_replaced"] = False
    result["artifacts_sha256"] = {str(path.relative_to(out)): hashlib.sha256(path.read_bytes()).hexdigest()
                                   for path in sorted(out.rglob("*")) if path.is_file()}
    _write_json(out/"precision_reference.json", result)
    return result


def build_precision_report(out):
    """Render saved MP diagnostics; no stationary solver is called here."""
    import textwrap
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    out = Path(out)
    result = json.loads((out/"precision_reference.json").read_text())
    mp = _context(max(int(cell["high_dps"]) for cell in result["cells"]))
    def log10(value):
        value = mp.mpf(value)
        return float(mp.log10(value)) if value > 0 else None
    colors = {g: color for g, color in zip(sorted({r["g"] for r in result["interactions"]}),
                                          ("#1766a1", "#c36512", "#548235"))}
    fig, axes = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True)
    table = []
    for g, color in colors.items():
        rows = sorted((r for r in result["interactions"] if r["g"] == g), key=lambda r:r["period_N"])
        x = [r["period_over_xi"] for r in rows]
        y = [log10(r["interaction_excess_decimal"]) for r in rows]
        axes[0, 0].plot(x, y, "o-", color=color, label=f"g={g:g}")
        dilute = [r for r in rows if r["period_over_xi"] >= 8
                  and r["positive_excess_resolved_100x_budget"]]
        if dilute:
            anchor = dilute[-1]
            anchor_x = anchor["period_over_xi"]
            anchor_y = log10(anchor["interaction_excess_decimal"])
            anchor_range = np.array([dilute[0]["period_over_xi"], anchor_x])
            axes[0, 0].plot(anchor_range, anchor_y-(anchor_range-anchor_x)/np.log(10),
                            "--", color=color, alpha=.7)
        significance = [log10(r["signal_to_budget_decimal"])-2 for r in rows]
        axes[0, 1].plot(x, significance, "o-", color=color, label=f"g={g:g}")
        axes[1, 0].plot(x, [r["log_scaled_exponential_amplitude"] for r in rows],
                        "o-", color=color, label=f"g={g:g}")
        cells = {cell["N"]: cell for cell in result["cells"] if cell["g"] == g}
        changes = [log10(cells[r["period_N"]]["energy_precision_change_decimal"]) for r in rows]
        allowances = [log10(r["interaction_budget_decimal"]) for r in rows]
        axes[1, 1].plot(x, changes, "o-", color=color, label=f"g={g:g}: precision change")
        axes[1, 1].plot(x, allowances, "--", color=color, label=f"g={g:g}: interaction allowance")
        for row in rows:
            table.append({"g":g, "period":row["period_N"], "reference":row["reference_N"],
                "p_over_xi":row["period_over_xi"], "log10_excess":log10(row["interaction_excess_decimal"]),
                "log10_allowance":log10(row["interaction_budget_decimal"]),
                "resolved":row["positive_excess_resolved_100x_budget"],
                "stability":cells[row["period_N"]].get("float64_stability_classification", "not computed")})
    axes[0, 0].set(title="A. Finite-reference interaction excess", xlabel=r"Period $p/\xi_{discrete}$",
                    ylabel=r"$\log_{10}(E_{p,1}-E_{ref,1})$")
    axes[0, 0].text(.03,.04,"Dashed: anchored exp(-p/xi) reference; no fitted slope", transform=axes[0,0].transAxes,fontsize=8)
    axes[0, 1].axhline(0, color="#666666", ls="--", lw=.8)
    axes[0, 1].set(title="B. Separation from the MP numerical allowance", xlabel=r"Period $p/\xi_{discrete}$",
                    ylabel=r"$\log_{10}[Y/(100\,\epsilon_Y)]$")
    axes[1, 0].set(title="C. Exponential rescaling", xlabel=r"Period $p/\xi_{discrete}$",
                    ylabel=r"$\ln(E_{p,1}-E_{ref,1})+p/\xi_{discrete}$")
    axes[1, 1].set(title="D. Precision-doubling diagnostics", xlabel=r"Period $p/\xi_{discrete}$",
                    ylabel="Log10 of absolute energy diagnostic")
    for ax in axes.flat:
        ax.grid(alpha=.2)
        ax.legend(fontsize=8, frameon=False)
    fig.suptitle("Independent arbitrary-precision stationary-profile control\nRestricted branches; production C equilibrium library remains unchanged",fontsize=13)
    figure_directory = out/"figures"
    figure_directory.mkdir(exist_ok=True)
    for extension in ("png", "pdf", "svg"):
        fig.savefig(figure_directory/f"precision_interactions.{extension}", dpi=180)
    guide = """# Arbitrary-precision interaction reference: figure and methods guide

This is a separate diagnostic of stationary branches of the discrete FK model.
It preserves the production C library and its uncertainty-qualified equilibrium
selection. The main transition analysis remains the appropriate source for
which winding sector wins. These calculations answer a narrower question:
can positive finite-period interaction differences remain present after the
differences become smaller than ordinary double-precision energy resolution?

## Model, restrictions, and independent parameter convention

Each cell has an even number p of particles, winding j=1, and twisted continuation
u[n+p]=u[n]+1. The bond-centered reflection u[p-1-i]=1-u[i] is an explicit
restriction. Only the first half is solved, while all p force equations are
checked after reconstructing the full cell. Reflection removes the continuous
translation direction from the Newton solve. It does not prove stability against
all unrestricted perturbations. A separate full float64 Hessian screen therefore
retains positive-curvature and soft/unresolved classifications; soft/unresolved
does not mean an exact zero eigenvalue or a gapless phason.

The MP problem uses the nominal decimal couplings 0.0001, 0.001 and 0.01. The
exact represented binary64 values used by ordinary C calculations differ very
slightly. Both conventions are recorded. Every interaction subtraction compares
MP energies at one identical nominal decimal coupling. No production C energy
is subtracted from an MP energy, and these MP values do not silently replace C
sector energies.

## Stationary equations and Newton algorithm

Let h=p/2. For i=0 the reduced gradient is
3*u[0]-u[1]+2*pi*g*sin(2*pi*u[0]); interior entries have elastic part
2*u[i]-u[i-1]-u[i+1]; the last entry has elastic part
3*u[h-1]-u[h-2]-1. The diagonal Jacobian is 3+4*pi^2*g*cos(2*pi*u) at the
endpoints and 2+4*pi^2*g*cos(2*pi*u) inside, with off-diagonal entries -1.
These equations are half the gradient of the full reflection-restricted energy.
A tridiagonal Thomas solve gives the Newton step with O(p) storage. Backtracking
requires decreasing force norm and nonincreasing energy up to an explicitly
precision-scaled summation slack. The continuum kink is only an initial guess;
the final equations and energies are fully discrete.

Each cell is solved independently at d and 2*d decimal digits from the analytic
seed. The maximum full-chain force must be below 10^[-(d-20)], allowing only a
small explicitly recorded rounding slack. All coordinates, iterations, accepted
steps, energies, force residuals and symmetry checks are saved for both solves.
Precision doubling checks numerical convergence of the stationary branch. It
does not certify a global minimum or enumerate branches excluded by reflection.

## Reference and numerical allowance

For each coupling, the reference period is twice the largest plotted period.
The plotted excess is Y=E[p,1]-E[reference,1]. The reference energy is finite-size,
not an asserted exact infinite-system soliton energy. Periodic images still
exist in the reference; the larger cell strongly suppresses them in the dilute
regime but does not remove them as an identity.

A cell allowance is its absolute energy change between d and 2*d digits plus
64*p*eps_d*max(1,|E|). The interaction allowance adds the two cell allowances.
This is a conservative empirical precision diagnostic, not a mathematically
certified interval or an allowance for unseen minima. Positive excess is labeled
resolved only if it exceeds 100 times this allowance. The displayed excesses
must not be rounded to equal energies just because a conventional decimal
format cannot show their difference.

## Panel A: logarithmic interaction excess

The horizontal coordinate is the cell period divided by the independent exact
discrete tail reference xi=[acosh(1+2*pi^2*g)]^-1. The vertical coordinate is
log10(Y). A value -100 means positive excess 10^-100, not zero. Logs are evaluated
in arbitrary precision before conversion to plotting floats, preventing
underflow of tiny values. Different coupling colors retain the actual computed
energies. Dashed lines have the fixed decay exponent -p/xi, anchored at the most
isolated resolved point with p/xi>=8. Neither a slope nor an exponent is fitted
to obtain these lines. Agreement tests the exponential-interaction benchmark;
shorter periods can show overlap corrections.

## Panel B: numerical significance

The vertical coordinate is log10[Y/(100*allowance)]. Values above zero pass the
stated resolution screen. This is a deterministic precision margin, not a
statistical significance or confidence level. It separates a small physical
number from a number that is numerically unresolved at the precision used.

## Panel C: exponential rescaling

Adding p/xi to ln(Y) removes the leading exponential decay. A nearly constant
curve supports an approximately constant prefactor over that displayed range.
Deviation at less isolated periods can be a finite-overlap correction; the
reference itself remains finite. This panel does not establish a universal
critical exponent, a thermodynamic phase diagram, or a phason gap.

## Panel D: precision change and allowance

Solid traces show |E[d digits]-E[2*d digits]| for each plotted cell. Dashed traces
show the interaction allowance, which also includes the larger reference and
the conservative arithmetic scale. These quantities should remain far below
the interaction excess in panel A for a resolved sign. Different couplings use
different decimal precisions, so their numerical floors are deliberately
different. The panel compares computations, not repeated physical experiments.

## Why apparent insertion ties can occur

The production equilibrium branches have B_j=C_j-delta*j. Repeated arrays of
well-separated defects can have an interaction excess exponentially small in
their separation. Ordinary precision can then represent several C_j values as
effectively linear in j, leaving their insertion crossings numerically tied.
An observed finite-size cluster of nearly equal insertion mismatches can reflect
this numerical resolution limit. It is not by itself a first-order transition.
This diagnostic exhibits one explicit branch on which positive repulsion can be
resolved beyond ordinary precision. It does not establish that the branch is
the globally selected large-cell state in every sector.

Optional repeated-array rows use C[N,j]=j*E[p,1] when N=j*p. This is explicit
periodic repetition of one stationary cell, with physical length (N+j)*b.
Those rows are restricted rational-array diagnostics. They have not been
independently minimized with every large-cell degree of freedom and cannot
exclude states that break the imposed repetition.

## Files and reproduction

config.json records every period, coupling, precision and requested Hessian
backend. requirements-precision.txt records mpmath. source/ archives the exact
module and tests. cells/ contains all decimal coordinates and solver histories
at both precisions plus separate full float64 Hessian modes when requested.
precision_reference.json contains reference differences, budgets, checks,
restricted repetitions and artifact hashes. figures/ contains this figure as
PNG, PDF and SVG. PRECISION_REFERENCE_REPORT.pdf combines the explanation,
numeric table and figure. This guide is the accompanying text source.

Re-run the independent campaign in a new empty output directory; existing
outputs are rejected. Rendering the report reads the saved reference JSON and
does not call the stationary solver. The production library is never rewritten.
"""
    (out/"GUIDE.md").write_text(guide, encoding="utf-8")
    def text_pages(pdf, title, sections):
        page = None; ax = None; y = 0
        def next_page():
            nonlocal page, ax, y
            if page is not None:
                pdf.savefig(page); plt.close(page)
            page = plt.figure(figsize=(8.27, 11.69)); ax = page.add_axes([0, 0, 1, 1]); ax.axis("off")
            ax.text(.075,.95,title,fontsize=14,weight="bold",va="top")
            ax.text(.075,.035,"FK supplementary precision control | Explicit restricted stationary branches",fontsize=7)
            y=.895
        next_page()
        for heading, body in sections:
            if y < .18: next_page()
            ax.text(.075,y,heading,fontsize=10.5,weight="bold",va="top");y-=.028
            for paragraph in body.split("\n\n"):
                for line in textwrap.wrap(" ".join(paragraph.split()), width=99):
                    if y < .075: next_page()
                    ax.text(.075,y,line,fontsize=9.2,va="top");y-=.015
                y-=.009
            y-=.01
        pdf.savefig(page);plt.close(page)
    chunks = guide.split("\n## ")
    sections = [("Scope", chunks[0].split("\n\n",1)[1])]
    sections += [(chunk.split("\n",1)[0], chunk.split("\n",1)[1]) for chunk in chunks[1:]]
    with PdfPages(out/"PRECISION_REFERENCE_REPORT.pdf", metadata={"Title":"FK arbitrary-precision stationary-profile diagnostic"}) as pdf:
        overview = f"{len(result['cells'])} finite cells at two precisions, {len(result['interactions'])} interaction comparisons. All supplied checks passed: {result['all_checks_passed']}. Production C library replaced: {result['production_library_replaced']}."
        text_pages(pdf,"Precision reference: methods and interpretation",[("Numerical inventory",overview)]+sections)
        pdf.savefig(fig)
        page=plt.figure(figsize=(8.27,11.69));ax=page.add_axes([.06,.10,.88,.82]);ax.axis("off")
        ax.text(0,1.05,"Resolved finite-reference excesses",fontsize=14,weight="bold",transform=ax.transAxes)
        cells = [[f"{row['g']:g}",str(row['period']),str(row['reference']),f"{row['p_over_xi']:.3f}",
                  f"{row['log10_excess']:.3f}" if row['log10_excess'] is not None else "nonpositive",
                  f"{row['log10_allowance']:.3f}","yes" if row['resolved'] else "no"] for row in table]
        tab=ax.table(cellText=cells,colLabels=["g","p","reference","p/xi","log10 Y","log10 eps","resolved"],
                     loc="upper center",cellLoc="center")
        tab.auto_set_font_size(False);tab.set_fontsize(9);tab.scale(1,1.5)
        ax.text(0,.15,"Y=E[p,1]-E[reference,1]; resolved means Y>100*empirical MP allowance.\nReference finite; nominal decimal g; restricted branches; no C energy subtraction.",
                fontsize=9,transform=ax.transAxes,va="top")
        pdf.savefig(page);plt.close(page)
    plt.close(fig)
    result["report"] = "PRECISION_REFERENCE_REPORT.pdf"
    result["guide"] = "GUIDE.md"
    result["figures"] = [f"figures/precision_interactions.{extension}" for extension in ("png","pdf","svg")]
    result["artifacts_sha256"] = {str(path.relative_to(out)):hashlib.sha256(path.read_bytes()).hexdigest()
                                   for path in sorted(out.rglob("*")) if path.is_file() and path.name != "precision_reference.json"}
    _write_json(out/"precision_reference.json",result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--g", type=float, required=True)
    parser.add_argument("--periods", required=True, help="comma-separated even periods")
    parser.add_argument("--reference-n", type=int, required=True)
    parser.add_argument("--dps", type=int, default=80)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--no-stability", action="store_true")
    args = parser.parse_args()
    specification = {"g": args.g, "periods": [int(value) for value in args.periods.split(",")],
                     "reference_N": args.reference_n, "dps": args.dps}
    result = run_reference_campaign([specification], args.out,
                                     stability_backend=None if args.no_stability else "sparse_cpu")
    print(json.dumps({"out": str(args.out), "all_checks_passed": result["all_checks_passed"],
                      "cells": len(result["cells"]), "wall_seconds": result["wall_seconds"]}, indent=2))


if __name__ == "__main__":
    main()
