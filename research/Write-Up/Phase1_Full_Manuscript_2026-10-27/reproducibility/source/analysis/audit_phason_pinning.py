#!/usr/bin/env python3
"""Read-only independent audit of Stage 4 saved numerical arrays.

Only Python standard-library and NumPy numerical expressions are used. No
production numerical functions are imported; no state is relaxed or modified.
The preliminary mode allows an in-progress campaign. --final requires complete
agreement between equilibrium, spectral and fixed-mean state inventories.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import platform
import sys
import time

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read_snapshot(path):
    raw = Path(path).read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def write_json(path, data):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False,
        default=lambda x: x.tolist() if isinstance(x, np.ndarray) else x.item())+"\n")


def check(checks, name, value, tolerance, detail=""):
    checks.append(dict(name=name, value=float(value), tolerance=float(tolerance),
        passed=bool(np.isfinite(value) and abs(value) <= tolerance), detail=detail))


def compare(checks, name, first, second, tolerance, detail=""):
    a, b = np.asarray(first), np.asarray(second)
    if a.shape != b.shape:
        check(checks, name+":shape", 1, 0, f"{a.shape} != {b.shape}")
        return
    check(checks, name, np.max(abs(a-b)) if a.size else 0, tolerance, detail)


def load_csv(path):
    data = np.genfromtxt(path, delimiter=",", names=True)
    if data.ndim != 1 or len(data) < 2:
        raise ValueError("Expected a multirow state CSV: "+str(path))
    return data, np.asarray(data["u"], float)


def independent_state(u, j, g):
    """Long-double differences, trig, sums and projected gradient."""
    a = np.asarray(u, dtype=np.longdouble)
    n = len(a)
    difference = np.empty(n, dtype=np.longdouble)
    difference[:-1] = a[1:]-a[:-1]
    difference[-1] = a[0]+j-a[-1]
    phase = a-np.rint(a)
    pi = np.arccos(np.longdouble(-1))
    energy = np.sum(difference**2/2+2*np.longdouble(g)*np.sin(pi*phase)**2, dtype=np.longdouble)
    gradient = np.roll(difference, 1)-difference+2*pi*np.longdouble(g)*np.sin(2*pi*phase)
    grad_mean = np.mean(gradient, dtype=np.longdouble)
    projected = gradient-grad_mean
    curvature = np.asarray(4*pi*pi*np.longdouble(g)*np.cos(2*pi*phase), float)
    i = np.arange(n)
    residue = (i*j) % n
    lift = a-np.floor(np.asarray(i, np.longdouble)*j/n)
    ordered = lift[np.argsort(residue)]
    hull_steps = np.r_[np.diff(ordered), ordered[0]+1-ordered[-1]]
    return dict(energy=energy, gradient=gradient, curvature=curvature,
                max_force=float(np.max(abs(gradient))), grad_mean=float(grad_mean),
                projected_max_force=float(np.max(abs(projected))),
                mean=float(np.mean(a, dtype=np.longdouble)), mean_long=np.mean(a, dtype=np.longdouble),
                winding_error=float(np.sum(difference, dtype=np.longdouble)-j),
                min_bond=float(np.min(1+difference)),
                hull_order_violation=float(max(0, -np.min(hull_steps))),
                hull_max_step=float(np.max(hull_steps)))


def centers_independent(u, j):
    a = np.r_[np.asarray(u, np.longdouble), np.longdouble(u[0])+j]
    centers, levels = [], []
    for i in range(len(u)):
        left, right = a[i], a[i+1]
        if right <= left:
            continue
        # Enumerate half-integers explicitly; this is independent of the
        # production ceil-bin implementation.
        low, high = int(np.floor(left-.5))-1, int(np.floor(right-.5))+2
        for k in range(low, high+1):
            level = np.longdouble(k)+np.longdouble(.5)
            if left <= level < right:
                centers.append(float(i+(level-left)/(right-left)))
                levels.append(float(level))
    return np.asarray(centers), np.asarray(levels)


def direct_amplitudes(positions, length, indices):
    """Direct physical phases with long-double coordinate/angle arithmetic."""
    pi = np.arccos(np.longdouble(-1))
    x = np.remainder(np.asarray(positions, np.longdouble), np.longdouble(length))
    result = []
    for k in indices:
        angle = 2*pi*np.remainder(np.longdouble(int(k))*x/length, 1)
        result.append(complex(np.sum(np.cos(angle), dtype=np.longdouble),
                              -np.sum(np.sin(angle), dtype=np.longdouble)))
    return np.asarray(result)


def audit_spectrum(out, state, u, checks, fft_rows):
    name, n, j, g = state["id"], state["N"], state["j"], state["g"]
    length, x = n+j, np.arange(n)+u
    ci, level = centers_independent(u, j)
    cx = np.mod(ci+level, length)
    check(checks, name+":soliton_count", len(ci)-j, 0)
    with np.load(out/state["spectrum_path"], allow_pickle=False) as z:
        spec = {k: z[k] for k in z.files}
    compare(checks, name+":spectrum_coordinates", spec["u"], u, 0)
    compare(checks, name+":center_index", spec["centers_index"], ci, 3e-10)
    compare(checks, name+":center_physical", spec["centers_physical"], cx, 3e-10)
    k, q = spec["k"], spec["Q"]
    compare(checks, name+":physical_Q_geometry", q, 2*np.pi*k/length, 3e-15)
    check(checks, name+":physical_forward_peak", spec["particle_S"][0]-n, 3e-10)
    selected_k = np.unique(np.clip(np.r_[0, 1, j, 2*j, n-j, n, n+j, n+2*j,
        2*(n+j), np.linspace(0, 2*(n+j), 19, dtype=int)], 0, int(k[-1])))
    selected_rows = np.searchsorted(k, selected_k)
    amp = direct_amplitudes(x, length, selected_k)
    compare(checks, name+":independent_particle_amplitudes", spec["particle_amplitude"][selected_rows]/n, amp/n, 5e-12)
    compare(checks, name+":independent_particle_powers", spec["particle_S"][selected_rows]/n, abs(amp)**2/n**2, 5e-12)
    cs = direct_amplitudes(cx, length, spec["soliton_k"])
    compare(checks, name+":independent_soliton_powers", spec["soliton_S"], abs(cs)**2/j, 2e-9)
    check(checks, name+":soliton_forward_peak", spec["soliton_S"][0]-j, 3e-12)
    ul = np.asarray(u, np.longdouble)
    rho = np.r_[np.diff(ul), ul[0]+j-ul[-1]].astype(float)
    centered = rho-np.mean(rho)
    ft = np.fft.fft(centered)
    compare(checks, name+":topological_density", spec["rho_topological"], rho, 0)
    compare(checks, name+":topological_FFT_power", spec["topological_S"], abs(ft[spec["topological_k"] % n])**2/n, 5e-14)
    compare(checks, name+":topological_q_geometry", spec["topological_q"], 2*np.pi*spec["topological_k"]/n, 3e-15)
    check(checks, name+":topological_winding", np.sum(rho, dtype=np.longdouble)-j, 1e-12)
    fft_measured = []
    factors = sorted(int(key[len("fft_S_"):]) for key in spec if key.startswith("fft_S_"))
    for factor in factors:
        grid = 2**int(np.ceil(np.log2(factor*length)))
        fraction = np.mod(x, length)/length*grid
        left = np.floor(fraction).astype(int)
        right_weight = fraction-left
        # bincount is independent of production's add.at implementation.
        counts = np.bincount(left % grid, weights=1-right_weight, minlength=grid)
        counts += np.bincount((left+1) % grid, weights=right_weight, minlength=grid)
        check(checks, name+f":CIC_mass_{factor}", np.sum(counts)-n, 2e-9)
        corrected = np.fft.fft(counts)[k % grid]/np.sinc(k/grid)**2
        compare(checks, name+f":CIC_corrected_power_{factor}", spec["fft_S_"+str(factor)]/n,
                abs(corrected)**2/n**2, 5e-12)
        error = float(np.max(abs(corrected-spec["particle_amplitude"]))/n)
        fft_measured.append(error)
        rows = [r for r in fft_rows if r["id"] == name and r["grid_size"] == grid]
        check(checks, name+f":FFT_table_unique_{factor}", len(rows)-1, 0)
        if rows:
            check(checks, name+f":FFT_table_error_{factor}", error-rows[0]["amplitude_error_corrected"], 5e-12)
    check(checks, name+":FFT_final_error_metadata", fft_measured[-1]-state["fft_final_error"], 5e-12)
    if "fft_final_grid_factor" in state:
        check(checks, name+":FFT_final_factor", state["fft_final_grid_factor"]-factors[-1], 0)
        check(checks, name+":FFT_final_grid_size", state["fft_final_grid_size"]-
              2**int(np.ceil(np.log2(factors[-1]*length))), 0)
    return dict(id=name, source_spectrum=state["spectrum_path"], particle_reciprocal_points=len(k),
                independent_direct_points=len(selected_k), center_count=len(ci),
                fft_errors=fft_measured)


def audit_modes(out, state, u, checks, mode_rows):
    name, n, j, g = state["id"], state["N"], state["j"], state["g"]
    length = n+j
    curvature = 4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
    forward = np.r_[u[1:].astype(np.longdouble), np.longdouble(u[0])+j]
    backward = np.r_[np.longdouble(u[-1])-j, u[:-1].astype(np.longdouble)]
    raw_tangent = -np.asarray((forward-backward)/2, float)
    rows_out = []
    for branch in state["branches"]:
        theta = branch["theta"]
        with np.load(out/branch["path"], allow_pickle=False) as z:
            data = {k: z[k] for k in z.files}
        values, v = data["eigenvalues"], data["eigenvectors"]
        count = len(values)
        check(checks, name+f":mode_shape_theta{theta}", 0 if v.shape == (n, count) else 1, 0)
        check(checks, name+f":sorted_lambdas_theta{theta}", max(0, -float(np.min(np.diff(values)))), 2e-14)
        hv = (2+curvature[:, None])*v
        hv[1:] -= v[:-1]
        hv[:-1] -= v[1:]
        hv[0] -= np.exp(-1j*theta)*v[-1]
        hv[-1] -= np.exp(1j*theta)*v[0]
        rr = np.linalg.norm(hv-v*values, axis=0)
        ortho = np.linalg.norm(v.conj().T@v-np.eye(count), ord=np.inf)
        check(checks, name+f":independent_residual_theta{theta}", np.max(rr), 3e-12)
        compare(checks, name+f":residual_metadata_theta{theta}", rr, data["residuals"], 2e-14)
        check(checks, name+f":independent_orthogonality_theta{theta}", ortho, 2e-9)
        check(checks, name+f":q_theta_geometry{theta}", branch["q"]-theta/length, 1e-18)
        check(checks, name+f":q_npz_geometry{theta}", float(data["q"])-theta/length, 1e-18)
        check(checks, name+f":theta_npz{theta}", float(data["theta"])-theta, 0)
        check(checks, name+f":lambda0_metadata_theta{theta}", values[0]-branch["lambda0"], 0)
        tangent = raw_tangent*np.exp(1j*theta*np.arange(n)/n)
        tangent /= np.linalg.norm(tangent)
        compare(checks, name+f":phase_tangent_theta{theta}", data["phase_tangent"], tangent, 3e-15)
        projection = abs(tangent.conj()@v)**2/np.sum(abs(v)**2, axis=0)
        compare(checks, name+f":phase_overlap_theta{theta}", data["phase_overlap"], projection, 3e-12)
        basis, _ = np.linalg.qr(v[:, :j], mode="reduced")
        overlap = float(np.sum(abs(basis.conj().T@tangent)**2))
        check(checks, name+f":low_band_subspace_theta{theta}", branch["low_band_phase_overlap"]-overlap, 3e-12)
        width = values[min(j-1, count-1)]-values[0]
        check(checks, name+f":low_band_width_theta{theta}", branch["low_band_width"]-width, 2e-15)
        weight = abs(v)**2
        participation = np.sum(weight, axis=0)**2/(n*np.sum(weight**2, axis=0))
        compare(checks, name+f":participation_theta{theta}", data["participation"], participation, 3e-12)
        physical_Q = 2*np.pi*data["carrier_indices"]/length+theta/length
        compare(checks, name+f":density_carrier_geometry_theta{theta}", data["Q"], physical_Q, 3e-15)
        x = np.arange(n)+u
        response = -1j*physical_Q[:, None]*(np.exp(-1j*physical_Q[:, None]*x)@v)
        compare(checks, name+f":density_visibility_theta{theta}", data["density_weights"], abs(response)**2/n, 2e-11)
        engineering_floor = max(10*float(np.max(rr)), 64*np.finfo(float).eps*(4+max(abs(curvature))),
                                state["refinement_H_diagonal_change"])
        check(checks, name+f":resolution_floor_not_understated_theta{theta}",
              max(0, engineering_floor-branch["resolution"]), 5e-15)
        selected_rows = [r for r in mode_rows if r["id"] == name and r["theta"] == theta]
        check(checks, name+f":mode_table_count_theta{theta}", len(selected_rows)-count, 0)
        for record in selected_rows:
            k = record["mode"]
            check(checks, name+f":mode_table_lambda_theta{theta}_{k}", record["lambda_signed"]-values[k], 0)
            if "frequency_status" in record:
                expected = ("resolved_real" if values[k] > record["resolution"] else
                            "resolved_imaginary" if values[k] < -record["resolution"] else
                            "unresolved_near_zero")
                # Preserve the writer's textual convention while independently
                # checking whether any unresolved mode is assigned a frequency.
                check(checks, name+f":resolved_frequency_flag_theta{theta}_{k}",
                      0 if (record["omega"] is not None) == (values[k] > record["resolution"]) else 1, 0)
                if record["omega"] is not None:
                    check(checks, name+f":resolved_frequency_value_theta{theta}_{k}",
                          record["omega"]-np.sqrt(values[k]), 1e-15)
        rows_out.append(dict(id=name, theta=theta, mode_count=count, lambda0=float(values[0]),
            residual_max=float(max(rr)), orthogonality_error=float(ortho),
            low_band_phase_overlap=overlap, low_band_width=float(width),
            resolution=branch["resolution"], density_weight_soliton_sum=float(np.sum(abs(response[0])**2/n))))
    q0 = next(b for b in state["branches"] if b["theta"] == 0)
    status = ("resolved_positive" if q0["lambda0"] > q0["resolution"] else
              "resolved_negative" if q0["lambda0"] < -q0["resolution"] else "unresolved_near_zero")
    check(checks, name+":gap_status", 0 if status == state["gap_status"] else 1, 0)
    check(checks, name+":state_lambda0", state["lambda0"]-q0["lambda0"], 0)
    if status == "resolved_positive":
        check(checks, name+":resolved_omega0", state["omega0"]-np.sqrt(q0["lambda0"]), 1e-15)
    else:
        check(checks, name+":unresolved_omega0_not_asserted", 0 if state["omega0"] is None else 1, 0)
    check(checks, name+":omega_resolution", state["omega_resolution"]-np.sqrt(q0["resolution"]), 1e-15)
    return rows_out


def audit_phases(out, phase, results_by_id, checks):
    summaries = []
    grouped = {}
    for row in phase["rows"]:
        name, n, j, g = row["id"], row["N"], row["j"], row["g"]
        key = f"{name}:{row['branch']}{row['point']}"
        path = out/row["state_path"]
        check(checks, key+":state_SHA", 0 if sha(path) == row["state_sha256"] else 1, 0)
        csv, u = load_csv(path)
        independent = independent_state(u, j, g)
        raw = json.loads(path.with_name("result.json").read_text())
        point = json.loads(path.with_name("point.json").read_text())
        check(checks, key+":point_SHA", 0 if point["state_sha256"] == row["state_sha256"] else 1, 0)
        compare(checks, key+":C_force_expression", -independent["gradient"], csv["force"], 5e-14)
        compare(checks, key+":physical_positions", csv["x"], np.arange(n)+u, 5e-13)
        check(checks, key+":energy_decimal", independent["energy"]-np.longdouble(row["energy_decimal"]), 3e-15)
        check(checks, key+":C_energy", float(independent["energy"])-raw["energy"], 3e-13)
        check(checks, key+":projected_force", independent["projected_max_force"], 2.7e-13)
        check(checks, key+":projected_force_record", independent["projected_max_force"]-row["projected_max_force"], 5e-14)
        check(checks, key+":projected_force_C", independent["projected_max_force"]-raw["projected_max_force"], 5e-14)
        check(checks, key+":mean_constraint", independent["mean_long"]-np.longdouble(row["target_mean"]), 2e-14)
        check(checks, key+":mean_record", independent["mean"]-row["mean_u"], 2e-15)
        check(checks, key+":mean_gradient", independent["grad_mean"]-row["gradient_mean"], 5e-15)
        check(checks, key+":constraint_multiplier", n*independent["grad_mean"]-row["lambda_constraint"], 1e-11)
        check(checks, key+":winding", independent["winding_error"], 1e-12)
        period = math.gcd(n, abs(j))/n
        check(checks, key+":mean_phase_period", row["phase_period"]-period, 1e-18)
        check(checks, key+":C_mean_phase_period", raw["mean_phase_symmetry_period"]-period, 1e-18)
        check(checks, key+":C_converged_metadata", 0 if raw["converged"] == row["converged"] else 1, 0)
        check(checks, key+":stationarity_converged", int(not row["converged"]), 0)
        if name in results_by_id:
            base_mean = results_by_id[name]["mean_u"]
            check(checks, key+":phase_target_geometry", row["target_mean"]-base_mean-row["t_fraction"]*period, 5e-15)
        grouped.setdefault(name, []).append(row)
    for summary in phase["summaries"]:
        name, n, j = summary["id"], summary["N"], summary["j"]
        rows = grouped[name]
        check(checks, name+":phase_points_count", len({r["point"] for r in rows})-summary["points"], 0)
        energies = [np.longdouble(r["energy_decimal"]) for r in rows]
        selected = [min((r for r in rows if r["point"] == k and r["converged"]),
                        key=lambda r:np.longdouble(r["energy_decimal"])) for k in range(summary["points"])]
        selected_e = [np.longdouble(r["energy_decimal"]) for r in selected]
        base = min(selected_e)
        corrugation = float(max(selected_e)-base)
        closure = abs(float(selected_e[-1]-selected_e[0]))
        spread = max(float(max(np.longdouble(r["energy_decimal"]) for r in rows if r["point"] == k)-
            min(np.longdouble(r["energy_decimal"]) for r in rows if r["point"] == k)) for k in range(summary["points"]))
        compare(checks, name+":phase_selected_paths", np.array(summary["selected_point_paths"] == [r["state_path"] for r in selected], int), np.array(1), 0)
        check(checks, name+":phase_corrugation", corrugation-summary["corrugation_total"], 2e-18)
        check(checks, name+":phase_corrugation_perparticle", corrugation/n-summary["corrugation_perparticle"], 2e-20)
        check(checks, name+":phase_endpoint_closure_metadata", closure-summary["closure_error"], 2e-18)
        check(checks, name+":phase_branch_spread_metadata", spread-summary["branch_energy_spread"], 2e-18)
        floor = 256*np.finfo(float).eps*max(1, abs(float(base)))
        check(checks, name+":phase_energy_floor_metadata", floor-summary["empirical_energy_floor"], 1e-25)
        check(checks, name+":phase_closure_resolved_flag", int((closure > floor) != summary["closure_resolved"]), 0)
        expected_status = "resolved_corrugation" if corrugation > floor else "unresolved_corrugation"
        check(checks, name+":phase_corrugation_status", int(expected_status != summary["status"]), 0)
        for row, energy in zip(rows, energies):
            check(checks, name+f":phase_relative_energy_{row['branch']}{row['point']}", float(energy-base)-row["energy_relative"], 2e-18)
        summaries.append(dict(id=name, N=n, j=j, g=summary["g"], phase_period=math.gcd(n, abs(j))/n,
            corrugation_total=corrugation, N_times_corrugation=n*corrugation,
            closure_error=closure, branch_spread=spread, status=expected_status,
            note="Converged projected stationarity and sampled branch bookkeeping; not a certified constrained global minimum or a transition-path barrier."))
    return summaries


def independent_cyclic_response(u, g):
    """Full H inverse action via long-double Thomas + rank-one correction.

    This independent solver uses no SciPy sparse matrix or production Hessian
    function. It solves the *represented binary64 diagonal* of the archived
    operator, rather than silently changing its curvature through a different
    trigonometric precision. Long-double elimination improves the subtraction
    in the cyclic correction when the physical compliance is large.
    """
    n = len(u)
    alpha = 4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
    diagonal = np.asarray(2+alpha, np.longdouble)
    gamma = -diagonal[0]
    modified = diagonal.copy()
    modified[0] -= gamma
    modified[-1] -= np.longdouble(1)/gamma
    rhs = np.zeros((n, 2), np.longdouble)
    rhs[:, 0] = 1
    rhs[0, 1], rhs[-1, 1] = gamma, -1
    for i in range(1, n):
        factor = -1/modified[i-1]
        modified[i] -= factor*(-1)
        rhs[i] -= factor*rhs[i-1]
    solution = np.empty_like(rhs)
    solution[-1] = rhs[-1]/modified[-1]
    for i in range(n-2, -1, -1):
        solution[i] = (rhs[i]+solution[i+1])/modified[i]
    direct, update = solution[:, 0], solution[:, 1]
    coefficient = (direct[0]-direct[-1]/gamma)/(1+update[0]-update[-1]/gamma)
    response = direct-coefficient*update
    residual = diagonal*response-np.roll(response, 1)-np.roll(response, -1)-1
    intensive = n/np.sum(response, dtype=np.longdouble)
    backward = np.max(abs(residual))/(1+np.max(abs(response))*(4+np.max(abs(alpha))))
    return float(intensive), float(backward), float(np.max(abs(residual)))


def audit_derived(out, results, phase, checks):
    """Recompute hull/dispersion, full static compliance and local probes."""
    summaries = {row["id"]: row for row in phase["summaries"]}
    state_rows, probe_rows = [], []
    for state in results["states"]:
        name, n, j, g = state["id"], state["N"], state["j"], state["g"]
        _, u = load_csv(out/state["state_path"])
        independent = independent_state(u, j, g)
        if "hull_max_step" in state:
            check(checks, name+":hull_max_step", independent["hull_max_step"]-state["hull_max_step"], 3e-15)
            check(checks, name+":hull_max_step_times_N", n*independent["hull_max_step"]-state["hull_max_step_times_N"], 1e-11)
        fit = state.get("small_q_fit")
        if fit:
            small = [row for row in state["branches"] if row["theta"] <= 1]
            q, lam, error = (np.array([row[key] for row in small]) for key in ("q", "lambda0", "resolution"))
            resolved = lam-lam[0] > 5*(error+error[0])
            acceptable = np.count_nonzero(resolved) >= 2 and len(q) >= 4
            check(checks, name+":dispersion_fit_gate", int(acceptable != (fit["fit_status"] == "resolved_small_q_dispersion")), 0)
            if acceptable:
                x = (q/q[-1])**2
                design = np.column_stack([x, np.ones(len(x))])
                slope, intercept = np.linalg.lstsq(design, lam, rcond=None)[0]
                c2 = slope/q[-1]**2
                check(checks, name+":dispersion_c_squared", (c2-fit["c_squared"])/max(abs(c2), 1e-300), 2e-12)
                check(checks, name+":dispersion_fit_intercept", intercept-fit["intercept_signed"], 2e-18)
                check(checks, name+":dispersion_fit_rms", np.sqrt(np.mean((lam-design@np.array([slope, intercept]))**2))-fit["fit_rms"], 2e-18)
        summary = summaries[name]
        period = math.gcd(n, abs(j))/n
        check(checks, name+":intensive_corrugation_normalization", summary["energy_scaled_intensive_mean_max"]-
              summary["corrugation_total"]/(n*period**2), 3e-15)
        for row in phase["rows"]:
            if row["id"] == name:
                check(checks, name+f":phase_intensive_scale_{row['branch']}{row['point']}",
                      row["energy_scaled_intensive_mean"]-row["energy_relative"]/(n*period**2), 3e-15)
        output_row = dict(id=name, N=n, j=j, g=g, hull_max_step=independent["hull_max_step"])
        if "static_mean_stiffness_intensive" in summary:
            independent_stiffness, backward, residual = independent_cyclic_response(u, g)
            stored = summary["static_mean_stiffness_intensive"]
            condition_scale = (4+4*np.pi**2*g)/state["lambda0"]
            allowance = min(.1, max(2e-7, 8*np.finfo(float).eps*condition_scale))
            relative = abs(independent_stiffness/stored-1)
            check(checks, name+":independent_full_static_compliance", relative, allowance,
                  "Independent long-double cyclic solve versus sparse double solver; tolerance reflects represented-operator conditioning, not a rigorous physical interval.")
            check(checks, name+":independent_static_response_backward", backward, 2e-12)
            check(checks, name+":static_stiffness_positive", max(0, -independent_stiffness), 0)
            check(checks, name+":static_only_resolved_positive", int(state["gap_status"] != "resolved_positive"), 0)
            output_row.update(static_stiffness_intensive=independent_stiffness,
                              compliance_relative_difference=relative, compliance_backward=backward,
                              compliance_absolute_residual=residual)
            for probe in summary.get("local_curvature_probes", []):
                fraction, h = probe["fraction_step"], period*probe["fraction_step"]
                endpoints = {}
                for sign, key in ((-1, "minuspath"), (1, "pluspath")):
                    path = out/probe[key]
                    point = json.loads(path.with_name("point.json").read_text())
                    raw = json.loads(path.with_name("result.json").read_text())
                    csv, v = load_csv(path)
                    diag = independent_state(v, j, g)
                    label = name+f":curvature{fraction}_{sign}"
                    check(checks, label+":SHA", int(sha(path) != point["state_sha256"]), 0)
                    check(checks, label+":converged", int(not raw["converged"]), 0)
                    check(checks, label+":projected_gradient", diag["projected_max_force"], 2.7e-13)
                    check(checks, label+":constraint", diag["mean_long"]-np.longdouble(point["target_mean"]), 2e-14)
                    check(checks, label+":target_geometry", point["target_mean"]-state["mean_u"]-sign*h, 5e-15)
                    check(checks, label+":energy", diag["energy"]-np.longdouble(point["energy_decimal"]), 3e-15)
                    compare(checks, label+":C_forces", -diag["gradient"], csv["force"], 5e-14)
                    check(checks, label+":constraint_multiplier", n*diag["grad_mean"]-point["lambda_constraint"], 1e-11)
                    endpoints[sign] = point
                minus, plus = endpoints[-1], endpoints[1]
                force_stiffness = (plus["lambda_constraint"]-minus["lambda_constraint"])/(2*h*n)
                energy_stiffness = float((np.longdouble(plus["energy_decimal"])+np.longdouble(minus["energy_decimal"])-
                    2*np.longdouble(state["energy_decimal"]))/(np.longdouble(n)*np.longdouble(h)**2))
                check(checks, name+f":curvature_force_formula_{fraction}", force_stiffness-probe["kappa_force_intensive"], 1e-15)
                check(checks, name+f":curvature_energy_formula_{fraction}", energy_stiffness-probe["kappa_energy_intensive"], 1e-15)
                check(checks, name+f":curvature_energy_cancellation_floor_{fraction}",
                      summary["empirical_energy_floor"]/(n*h*h)-probe["energy_cancellation_floor"], 1e-15)
                check(checks, name+f":curvature_force_resolution_{fraction}",
                      2.1e-13/h-probe["force_resolution_estimate"], 1e-18)
                expected_status = ("resolved_local_force_response" if stored*h > 2.1e-12 else
                                   "unresolved_by_projected_force_tolerance")
                check(checks, name+f":curvature_force_gate_{fraction}", int(expected_status != probe["force_probe_status"]), 0)
                if expected_status == "resolved_local_force_response":
                    check(checks, name+f":resolved_static_force_agreement_{fraction}", abs(force_stiffness/independent_stiffness-1), .01,
                          "Resolved local force-response crosscheck; finite probe step permits a small nonlinear correction.")
                probe_rows.append(dict(id=name, g=g, N=n, fraction=fraction, force_probe_status=expected_status,
                    independent_static_stiffness=independent_stiffness, force_stiffness=force_stiffness,
                    relative_force_difference=abs(force_stiffness/independent_stiffness-1),
                    energy_cancellation_floor=probe["energy_cancellation_floor"]))
        state_rows.append(output_row)
    if "derived_checks" in phase:
        check(checks, "derived_upstream_failures", sum(not item["passed"] for item in phase["derived_checks"]), 0)
    return dict(states=state_rows, curvature_probes=probe_rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--final", action="store_true")
    args = parser.parse_args()
    started, checks = time.perf_counter(), []
    out = args.run.resolve()
    files = ("results.json", "equilibria.json", "phases.json", "config.json")
    snapshots, hashes = {}, {}
    for name in files:
        snapshots[name], hashes[name] = read_snapshot(out/name)
    results, equilibrium, phase, cfg = (snapshots[name] for name in files)
    states = results["states"]
    by_id = {r["id"]:r for r in states}
    eq_by_id = {r["id"]:r for r in equilibrium["states"]}
    phase_ids = {r["id"] for r in phase["summaries"]}
    check(checks, "analysis_unique_state_ids", len(states)-len(by_id), 0)
    check(checks, "analysis_states_in_equilibrium", len(set(by_id)-set(eq_by_id)), 0)
    check(checks, "reported_result_state_count", results["summary"]["states"]-len(states), 0)
    check(checks, "reported_phase_state_count", phase["summary"]["states"]-len(phase_ids), 0)
    if args.final:
        check(checks, "final_equilibrium_spectral_coverage", len(set(by_id)^set(eq_by_id)), 0)
        check(checks, "final_phase_spectral_coverage", len(set(by_id)^phase_ids), 0)
    actual_g = sorted({s["g"] for s in states})
    coverage = Counter(s["g"] for s in states)
    for g in actual_g:
        pairs = {(s["N"],s["j"]) for s in states if s["g"] == g}
        if args.final:
            check(checks, f"complete_approximant_coverage_g{g}", len(pairs ^ {tuple(p) for p in cfg["pairs"]}), 0)
    sampling = None
    if (out/"sampling_resolved.json").exists():
        sampling, hashes["sampling_resolved.json"] = read_snapshot(out/"sampling_resolved.json")
        compare(checks, "resolved_sampling_g_inventory", sampling["actual_g_values"], actual_g, 0)
        check(checks, "resolved_sampling_state_count", sampling["actual_states"]-len(states), 0)
        check(checks, "resolved_sampling_expected_count", sampling["expected_states"]-len(actual_g)*len(cfg["pairs"]), 0)
        requested = set(cfg["g_values"])
        for entry in sampling.get("adaptive_requests", []):
            requested.update(entry["g_values"])
        compare(checks, "resolved_sampling_declared_requests", sorted(requested), actual_g, 0)
    state_audit, spectral_audit, mode_audit = [], [], []
    for state in states:
        name, n, j, g = state["id"], state["N"], state["j"], state["g"]
        path = out/state["state_path"]
        check(checks, name+":selected_state_SHA", 0 if sha(path) == state["state_sha256"] else 1, 0)
        csv, u = load_csv(path)
        check(checks, name+":particle_count", len(u)-n, 0)
        compare(checks, name+":CSV_index", csv["index"], np.arange(n), 0)
        compare(checks, name+":CSV_physical_x", csv["x"], np.arange(n)+u, 5e-13)
        independent = independent_state(u, j, g)
        compare(checks, name+":independent_C_force", -independent["gradient"], csv["force"], 5e-14)
        check(checks, name+":longdouble_energy", independent["energy"]-np.longdouble(state["energy_decimal"]), 3e-15)
        check(checks, name+":force_stationarity", independent["max_force"], cfg["force_tolerance"]*1.05)
        check(checks, name+":force_metadata", independent["max_force"]-state["max_force"], 5e-14)
        check(checks, name+":winding", independent["winding_error"], 1e-12)
        check(checks, name+":mean_metadata", independent["mean"]-state["mean_u"], 2e-15)
        check(checks, name+":positive_bonds", max(0, -independent["min_bond"]), 0)
        check(checks, name+":Birkhoff_order", independent["hull_order_violation"], 1e-9)
        check(checks, name+":physical_cell_length", state["L"]-(n+j), 0)
        check(checks, name+":density_geometry", state["s"]-j/n, 1e-18)
        check(checks, name+":target_density_error", state["density_error"]-(j/n-cfg["target_density"]), 1e-18)
        spectral_audit.append(audit_spectrum(out, state, u, checks, results["fft_rows"]))
        mode_audit.extend(audit_modes(out, state, u, checks, results["mode_rows"]))
        state_audit.append(dict(id=name, N=n, j=j, g=g, max_force=independent["max_force"],
            lambda0=state["lambda0"], lambda_resolution=state["lambda_resolution"], gap_status=state["gap_status"],
            omega0=state["omega0"], low_band_phase_overlap=state["low_band_phase_overlap"],
            low_band_width=state["low_band_width"], bandwidth_to_floor=state["low_band_width"]/state["lambda_resolution"]))
    phase_audit = audit_phases(out, phase, by_id, checks)
    derived = audit_derived(out, results, phase, checks) if all("small_q_fit" in row for row in states) else None
    # Recompute booleans rather than trusting upstream "all_pass" summary flags.
    for label, source in (("harmonic", results), ("phase", phase)):
        failed = sum(not r["passed"] for r in source["checks"])
        check(checks, label+":upstream_check_failures", failed, 0)
    passed = sum(c["passed"] for c in checks)
    notes = [
        "Residual and orthogonality checks validate supplied-coordinate eigenpairs, not equilibrium global minimality.",
        "Weak-coupling signed lambda0 below the empirical coordinate/eigensolver floor is unresolved; its positive square root is not a resolved gap.",
        "A resolved finite-rational positive gap is not by itself an exact Aubry threshold for the irrational limit.",
        "Fixed-mean corrugation uses symmetry period gcd(N,j)/N. Its total amplitude can decrease approximately as 1/N while a local harmonic gap remains finite.",
        "Forward/reverse/fresh sampled stationary branches and endpoint closure do not certify a global constrained envelope, a migration path or a depinning force.",
        "Physical-particle diffraction, physical soliton-center diffraction and connected particle-index topological spectra use different coordinates and normalizations.",
        "No physical-time trajectory, lifetime, thermal ensemble or critical-window exponent estimate is supplied by this audit."]
    if set(actual_g)-set(cfg["g_values"]) and sampling is None:
        notes.append("Adaptive couplings are present outside initial config.g_values; preserve the adaptive execution/sampling declaration alongside the final manifest.")
    payload = dict(schema_version=1, created_utc=datetime.now(timezone.utc).isoformat(), final=args.final,
        summary=dict(check_count=len(checks), passed_check_count=passed, failed_check_count=len(checks)-passed,
            all_passed=passed == len(checks), spectral_states=len(states), equilibrium_states=len(eq_by_id),
            phase_states=len(phase_ids), mode_files=len(mode_audit), phase_points=len(phase["rows"]),
            actual_g_values=actual_g, configured_g_values=cfg["g_values"],
            states_per_g={str(k):v for k,v in coverage.items()}, wall_seconds=time.perf_counter()-started),
        snapshot_sha256=hashes, checks=checks, states=state_audit, spectra=spectral_audit,
        modes=mode_audit, phases=phase_audit, derived=derived, resolved_sampling=sampling, scientific_notes=notes,
        environment=dict(python=sys.version, numpy=np.__version__, platform=platform.platform()),
        audit_source_sha256=sha(__file__))
    target = args.out or out/"validation"/("audit_final.json" if args.final else "audit_preliminary.json")
    write_json(target, payload)
    text = ["# Independent Stage 4 numerical audit", "",
        f"{passed}/{len(checks)} checks pass. Spectral states: {len(states)}; fixed-mean points: {len(phase['rows'])}; saved Bloch files: {len(mode_audit)}.", "",
        "The audit imports no production numerical functions. It independently recomputes coordinate hashes, long-double energies and forces, physical Fourier sums, grid FFT normalizations, Bloch stencils, mode geometry, subspace projections and fixed-mean branch bookkeeping.", "",
        f"Observed couplings: {', '.join(format(g,'.9g') for g in actual_g)}.", "",
        "| N | j | g | signed lambda0 | empirical lambda floor | status | low-band tangent overlap |", "|---:|---:|---:|---:|---:|---|---:|"]
    for row in state_audit:
        text.append(f"| {row['N']} | {row['j']} | {row['g']:.8g} | {row['lambda0']:.8e} | {row['lambda_resolution']:.3e} | {row['gap_status']} | {row['low_band_phase_overlap']:.9f} |")
    text.extend(["", *["- "+note for note in notes], ""])
    failed = [c for c in checks if not c["passed"]]
    if failed:
        text.extend(["## Failures", "", *[f"- {c['name']}: {c['value']} versus tolerance {c['tolerance']}" for c in failed], ""])
    Path(target).with_suffix(".md").write_text("\n".join(text))
    print(json.dumps(payload["summary"], indent=2))
    for failure in failed:
        print("FAILED", failure)
    if failed:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
