#!/usr/bin/env python3
"""Analytic controls and a hash-verified saved Stage 3 harmonic reference.

No minimization or physical-time integration is performed. The saved rational
multisoliton reference validates reuse and interpretation of observables; it
does not itself establish a thermodynamic phason gap or a new stable minimum.
"""
from __future__ import annotations

import os
for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import shutil
import sys
import time

import numpy as np
import scipy

ROOT = Path(__file__).resolve().parents[1]
PARENT = ROOT/"parent_source" if (ROOT/"parent_source").is_dir() else ROOT
sys.path.append(str(PARENT/"analysis"))

from phason_modes import (apply_bloch, dense_bloch, density_mode_visibility,
                          mode_character, phase_tangent, solve_bloch,
                          soliton_translation_projections, subspace_overlap)
from structure_factor import (cic_structure_factor, particle_structure_factor,
                              physical_positions, point_structure_factor,
                              soliton_structure_factor,
                              topological_structure_factor)
from hessian_backends import solve as solve_real
from stage02_physics import evaluate
from stage03_spatial import independent_crossings

EXPECTED_SUMMARY_SHA = "fa4c1aa5c8f2bca2391ce8f33149474958a5b63c1a91a00a1bb82362a7bcab04"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, obj):
    def encode(item):
        if isinstance(item, np.ndarray):
            return item.tolist()
        if isinstance(item, np.generic):
            return item.item()
        raise TypeError(type(item).__name__)
    Path(path).write_text(json.dumps(obj, indent=2, allow_nan=False, default=encode)+"\n")


def check(checks, name, value, tolerance, detail=""):
    checks.append(dict(name=name, value=float(value), tolerance=float(tolerance),
                       passed=bool(np.isfinite(value) and abs(value) <= tolerance),
                       detail=detail))


def exact_controls(out, checks):
    """Dense/operator/Bloch controls and publication-friendly dispersion data."""
    g_locked, nplot = .002, 16
    theta_plot = np.linspace(0, np.pi, 41)
    free, locked = [], []
    exact_free, exact_locked = [], []
    for theta in theta_plot:
        ef = np.sort(4*np.sin((theta+2*np.pi*np.arange(nplot))/(2*nplot))**2)
        el = ef+4*np.pi**2*g_locked
        rf = solve_bloch(np.zeros(nplot), 0, 0, theta, nplot)
        rl = solve_bloch(np.zeros(nplot), 0, g_locked, theta, nplot)
        free.append(rf["eigenvalues"]); locked.append(rl["eigenvalues"])
        exact_free.append(ef); exact_locked.append(el)
        check(checks, f"free_dispersion_theta{theta:.9g}", np.max(abs(rf["eigenvalues"]-ef)), 5e-15)
        check(checks, f"locked_dispersion_theta{theta:.9g}", np.max(abs(rl["eigenvalues"]-el)), 5e-15)
        check(checks, f"free_residual_theta{theta:.9g}", np.max(rf["residuals"]), 1e-14)
        check(checks, f"locked_residual_theta{theta:.9g}", np.max(rl["residuals"]), 1e-14)
    np.savez_compressed(out/"analytic_dispersion.npz", N=nplot, L=nplot, g_locked=g_locked,
                        theta=theta_plot, q=theta_plot/nplot,
                        free_lambda=free, locked_lambda=locked,
                        exact_free_lambda=exact_free, exact_locked_lambda=exact_locked)
    rng = np.random.default_rng(20261025)
    for n in (2, 3, 4, 7, 22):
        u, theta = rng.normal(size=n), .651
        h = dense_bloch(u, 3, .002, theta)
        v = rng.normal(size=(n, 3))+1j*rng.normal(size=(n, 3))
        check(checks, f"dense_Hermiticity_N{n}", np.max(abs(h-h.conj().T)), 0)
        check(checks, f"independent_operator_N{n}", np.max(abs(h@v-apply_bloch(u, 3, .002, theta, v))), 6e-15)
        r = solve_bloch(u, 3, .002, theta, n)
        check(checks, f"dense_banded_spectrum_N{n}", np.max(abs(r["eigenvalues"]-np.linalg.eigvalsh(h))), 7e-15)
        check(checks, f"orthogonality_N{n}", r["orthogonality_error"], 3e-13)
    n, repeats, j, g = 7, 5, 2, .019
    u = np.array([.02, .04, .31, .91, 1.03, 1.37, 1.87])
    repeated = np.concatenate([u+m*j for m in range(repeats)])
    explicit = np.linalg.eigvalsh(dense_bloch(repeated, repeats*j, g, 0))
    folded = np.sort(np.concatenate([solve_bloch(u, j, g, 2*np.pi*m/repeats, n)["eigenvalues"]
                                     for m in range(repeats)]))
    check(checks, "explicit_repetition_vs_Bloch_union", np.max(abs(folded-explicit)), 1e-14)
    np.savez_compressed(out/"explicit_repetition.npz", explicit_lambda=explicit,
                        union_Bloch_lambda=folded, N=n, j=j, repeats=repeats, g=g)
    negative = solve_bloch(np.full(16, .5), 0, .002, 0, 3)["eigenvalues"][0]
    check(checks, "signed_negative_eigenvalue", negative+4*np.pi**2*.002, 2e-15,
          "Substrate-maximum configuration is intentionally unstable; no clipping permitted.")
    theta, band, n = .82, 4, 17
    k_index = (theta+2*np.pi*band)/n
    wave = np.exp(1j*k_index*np.arange(n))/np.sqrt(n)
    check(checks, "Bloch_boundary_plane_wave_sign", np.max(abs(
        apply_bloch(np.zeros(n), 0, 0, theta, wave)-4*np.sin(k_index/2)**2*wave)), 4e-15)
    return dict(dispersion_npz="analytic_dispersion.npz", explicit_repetition_npz="explicit_repetition.npz",
                dispersion_N=nplot, g_locked=g_locked,
                exact_formula="lambda_m=4*sin((theta+2*pi*m)/(2*N))**2; locked adds 4*pi**2*g",
                signed_negative_lambda=float(negative))


def diffraction_controls(out, checks):
    arrays = {}
    for label, n, j in (("locked", 32, 0), ("uniform_twisted", 35, 6)):
        k = np.arange(0, 2*n+1)
        u = j*np.arange(n)/n+.173
        direct = particle_structure_factor(u, j, k)
        expected = np.where(k % n == 0, n, 0)
        check(checks, f"{label}_Bragg_selection", np.max(abs(direct["S"]-expected)), 3e-12)
        check(checks, f"{label}_extinction", np.max(direct["S"][k % n != 0]), 1e-24)
        arrays.update({label+"_k": k, label+"_Q": direct["Q"], label+"_S": direct["S"],
                       label+"_exact_S": expected})
    length = 101.0
    positions = length*np.mod(np.arange(47)*.6180339887498949+.137, 1)
    indices = np.arange(1, 27)
    grids = np.array([512, 1024, 2048, 4096])
    raw_errors, corrected_errors = [], []
    for grid in grids:
        r = cic_structure_factor(positions, length, indices, int(grid))
        raw_errors.append(np.max(r["normalized_amplitude_error_raw"]))
        corrected_errors.append(np.max(r["normalized_amplitude_error_corrected"]))
        check(checks, f"CIC_mass_grid{grid}", r["mass_residual"], 2e-13)
    check(checks, "CIC_raw_refinement_ratio", raw_errors[-1]/raw_errors[0], 1/40)
    check(checks, "CIC_corrected_refinement_ratio", corrected_errors[-1]/corrected_errors[0], 1/40)
    check(checks, "CIC_final_normalized_amplitude_error", corrected_errors[-1], 2e-5)
    shifted = point_structure_factor(positions+.823, length, indices)
    original = point_structure_factor(positions, length, indices)
    check(checks, "physical_power_translation_invariance", np.max(abs(shifted["S"]-original["S"])), 2e-12)
    check(checks, "physical_amplitude_translation_phase", np.max(abs(shifted["amplitude"]-
        original["amplitude"]*np.exp(-1j*original["Q"]*.823))), 3e-12)
    arrays.update(cic_grids=grids, cic_error_raw=raw_errors, cic_error_corrected=corrected_errors)
    n, j = 127, 7
    i = np.arange(n)
    u = j*i/n+.13*np.sin(2*np.pi*11*i/n)
    t = topological_structure_factor(u, j)
    d = t["centered_density"]
    direct_c = np.array([np.mean(d*np.roll(d, -r)) for r in range(n)])
    check(checks, "topological_C_direct_vs_FFT", np.max(abs(direct_c-t["correlation"])), 1e-17)
    check(checks, "topological_FFT_C_equals_power", np.max(abs(np.fft.fft(direct_c).real-t["S"])), 8e-17)
    check(checks, "topological_fixed_winding", t["winding_sum"]-j, 2e-13)
    centers = 1.3+17*np.arange(8)
    s = soliton_structure_factor(centers, 8*17, np.arange(25))
    check(checks, "soliton_train_Bragg_selection", np.max(abs(s["S"]-np.where(s["k"] % 8 == 0, 8, 0))), 3e-13)
    arrays.update(topological_k=t["k"], topological_S=t["S"], topological_C=t["correlation"],
                  soliton_train_k=s["k"], soliton_train_S=s["S"])
    np.savez_compressed(out/"analytic_diffraction.npz", **arrays)
    return dict(diffraction_npz="analytic_diffraction.npz", cic_grid_sizes=grids.tolist(),
                cic_error_raw=list(map(float, raw_errors)), cic_error_corrected=list(map(float, corrected_errors)))


def character_controls(checks):
    n, j = 64, 2
    u = np.arange(n)*j/n+.08*np.sin(2*np.pi*np.arange(n)/n)
    tangent = phase_tangent(u, j)
    c = mode_character(u, j, tangent)
    check(checks, "phase_tangent_unit_norm", np.linalg.norm(tangent)-1, 5e-16)
    check(checks, "phase_tangent_self_overlap", c["phase_tangent_overlap"][0]-1, 2e-15)
    rng = np.random.default_rng(8)
    basis, _ = np.linalg.qr(np.column_stack([tangent, rng.normal(size=n)]))
    angle = .43
    rotation = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
    check(checks, "degenerate_subspace_rotation_invariance", subspace_overlap(tangent, basis)-
          subspace_overlap(tangent, basis@rotation), 3e-15)
    n = 20
    x = np.arange(n)+.1*np.sin(np.arange(n))
    v = np.cos(2*np.pi*np.arange(n)/n)/np.sqrt(n/2)
    q, eps = np.array([0, .4, 1.1]), 1e-5
    plus = np.exp(-1j*q[:, None]*(x+eps*v)).sum(axis=1)
    minus = np.exp(-1j*q[:, None]*(x-eps*v)).sum(axis=1)
    direct = np.abs((plus-minus)/(2*eps))**2/n
    actual = density_mode_visibility(x, v, q)[:, 0]
    check(checks, "physical_density_finite_difference_response", np.max(abs(actual-direct)), 1e-10)
    check(checks, "physical_Q0_number_conservation", actual[0], 0)
    n = 12
    modes = np.column_stack([np.ones(n)/np.sqrt(n), np.eye(n)[:, 0]])
    participation = mode_character(np.arange(n)/n, 1, modes)["participation_fraction"]
    check(checks, "participation_uniform_and_localized", np.max(abs(participation-[1, 1/n])), 2e-15)
    n, j, shift = 128, 2, .032
    u = j*np.arange(n)/n+.14*np.sin(2*np.pi*np.arange(n)/n)
    raw_norm = np.linalg.norm(-j/n-.14*np.sin(2*np.pi/n)*np.cos(2*np.pi*np.arange(n)/n))
    displacement = shift*raw_norm*phase_tangent(u, j).real
    projected = soliton_translation_projections(u, j, displacement, [2, 63, 126], width=8)
    check(checks, "center_translation_index_units", np.max(abs(projected[:, 0]-shift)), 2e-15)


def saved_reference(source, out, checks):
    summary_path = source/"analysis_summary.json"
    digest = sha(summary_path)
    if digest != EXPECTED_SUMMARY_SHA:
        raise ValueError("Saved Stage 3 summary does not match its sealed SHA256")
    summary = json.loads(summary_path.read_text())
    provenance_path = source/"provenance.json"
    manifest = json.loads(provenance_path.read_text())["artifacts_sha256"]
    row = next(r for r in summary["sectors"] if r["N"] == 2048 and r["j"] == 16 and r["g"] == .0001)
    spatial = next(r for r in summary["spatial"]["summary"] if r["sector_id"] == row["sector_id"])
    state_path, profile_path = source/row["state_path"], source/spatial["profile_path"]
    state_sha, profile_sha = sha(state_path), sha(profile_path)
    if state_sha != row["state_sha256"] or state_sha != manifest[row["state_path"]]:
        raise ValueError("Saved reference CSV hash changed")
    if profile_sha != manifest[spatial["profile_path"]]:
        raise ValueError("Saved reference spatial NPZ hash changed")
    u = np.genfromtxt(state_path, delimiter=",", names=True)["u"]
    with np.load(profile_path, allow_pickle=False) as z:
        profile_u = z["u"].copy()
    check(checks, "saved_CSV_vs_profile_coordinates", np.max(abs(u-profile_u)), 0)
    inputs = out/"source_inputs"
    inputs.mkdir()
    shutil.copy2(state_path, inputs/"saved_stage03_final.csv")
    shutil.copy2(profile_path, inputs/"saved_stage03_spatial.npz")
    check(checks, "saved_CSV_copy_SHA", 0 if sha(inputs/"saved_stage03_final.csv") == state_sha else 1, 0)
    check(checks, "saved_profile_copy_SHA", 0 if sha(inputs/"saved_stage03_spatial.npz") == profile_sha else 1, 0)
    n, j, g = len(u), row["j"], row["g"]
    diag = evaluate(u, j, g)
    check(checks, "saved_reference_force", diag["max_force"], 1.01e-12)
    check(checks, "saved_reference_winding", diag["winding_error"], 1e-12)
    check(checks, "saved_reference_energy_recomputation", diag["energy"]-row["energy"], 2e-15)
    crossings = independent_crossings(u, j)
    events = crossings["events"]
    center_index = np.array([event["center_index"] for event in events])
    center_physical = np.array([(event["center_index"]+event["level"]) % (n+j) for event in events])
    check(checks, "saved_reference_center_count", len(events)-j, 0)
    check(checks, "saved_reference_net_winding", crossings["net"]-j, 0)
    x, length = physical_positions(u, j)
    direct = particle_structure_factor(u, j, np.arange(2*(n+j)+1))
    soliton = soliton_structure_factor(center_physical, length, np.arange(8*j+1))
    topo = topological_structure_factor(u, j)
    arrays = dict(k=direct["k"], Q=direct["Q"], particle_amplitude=direct["amplitude"], particle_S=direct["S"],
                  soliton_k=soliton["k"], soliton_Q=soliton["Q"], soliton_S=soliton["S"],
                  topological_k=topo["k"], topological_q=topo["q_index"], topological_S=topo["S"],
                  rho_topological=topo["density"], centers_index=center_index,
                  centers_physical=center_physical, u=u, x=x)
    check(checks, "saved_reference_forward_peak", direct["S"][0]-n, 2e-10)
    fft_errors, fft_grids = [], []
    for factor in (16, 32, 64):
        grid = 2**int(np.ceil(np.log2(factor*length)))
        cic = cic_structure_factor(x, length, direct["k"], grid)
        arrays["fft_S_"+str(factor)] = cic["S_corrected"]
        fft_errors.append(float(np.max(cic["normalized_amplitude_error_corrected"])))
        fft_grids.append(grid)
        check(checks, f"saved_CIC_mass_factor{factor}", cic["mass_residual"], 1e-9)
    check(checks, "saved_CIC_final_amplitude_error", fft_errors[-1], .002)
    check(checks, "saved_CIC_error_refinement", fft_errors[-1]/fft_errors[0], .3)
    np.savez_compressed(out/"saved_reference_spectrum.npz", **arrays)
    mode_paths, mode_summary = {}, []
    for theta in (0.0, .5):
        if theta == 0:
            solved = solve_real(u, j, g, backend="sparse_cpu", k=j+4, guard=4, force_tolerance=1e-12)
            values = solved["validation_eigenvalues"]
            vectors = np.asarray(solved["validation_eigenvectors"], complex)
            residuals = np.linalg.norm(apply_bloch(u, j, g, theta, vectors)-vectors*values, axis=0)
            ortho = np.linalg.norm(vectors.conj().T@vectors-np.eye(len(values)), ord=np.inf)
            backend = "real_symmetric_cycle_banded_cpu"
            elapsed = solved["timings_seconds"]["total_s"]
        else:
            solved = solve_bloch(u, j, g, theta, k=j+4, guard=4)
            values, vectors, residuals = solved["eigenvalues"], solved["eigenvectors"], solved["residuals"]
            ortho, backend, elapsed = solved["orthogonality_error"], solved["backend"], solved["total_s"]
        char = mode_character(u, j, vectors, theta)
        tangent = phase_tangent(u, j, theta)
        low_band_overlap = subspace_overlap(tangent, vectors[:, :j])
        carriers = np.array([j, n, n+j, n-j, n+2*j])
        Q = 2*np.pi*carriers/length+theta/length
        weight = density_mode_visibility(x, vectors, Q)
        mode_path = "saved_reference_modes_theta"+format(theta, ".6g").replace(".", "d")+".npz"
        np.savez_compressed(out/mode_path, eigenvalues=values, eigenvectors=vectors, residuals=residuals,
                            phase_overlap=char["phase_tangent_overlap"], participation=char["participation_fraction"],
                            carrier_indices=carriers, Q=Q, density_weights=weight, phase_tangent=tangent,
                            theta=theta, q=theta/length)
        mode_paths[str(theta)] = mode_path
        check(checks, f"saved_mode_residual_theta{theta}", np.max(residuals), 2e-13)
        check(checks, f"saved_mode_orthogonality_theta{theta}", ortho, 2e-11)
        mode_summary.append(dict(theta=theta, q=theta/length, lambda0=float(values[0]),
                                 max_residual=float(np.max(residuals)), orthogonality_error=float(ortho),
                                 low_band_phase_overlap=low_band_overlap, mode_count=len(values),
                                 backend=backend, total_s=elapsed))
    zero = mode_summary[0]
    return dict(sector_id=row["sector_id"], N=n, j=j, g=g, L=length,
                source_run=str(source), source_summary_sha256=digest,
                source_manifest_sha256=sha(provenance_path), state_path=str(state_path), state_sha256=state_sha,
                profile_path=str(profile_path), profile_sha256=profile_sha,
                copied_state_path="source_inputs/saved_stage03_final.csv",
                copied_profile_path="source_inputs/saved_stage03_spatial.npz",
                spectrum_npz="saved_reference_spectrum.npz", mode_npz=mode_paths,
                theta_values=[0, .5], modes=mode_summary, max_force=diag["max_force"],
                lambda0=zero["lambda0"], low_band_phase_overlap=zero["low_band_phase_overlap"],
                fft_grid_sizes=fft_grids, fft_normalized_amplitude_errors=fft_errors,
                gap_status="not_inferred_from_reused_reference",
                interpretation="Finite rational, approximately 16-fold repeated soliton lattice, reused without minimization. Signed soft/negative eigenvalues are retained. Its Stage 3 force resolution and rounding preclude an exact-zero or thermodynamic stability/gap assertion.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source-run", type=Path, default=Path("/mnt/c/Smectic-A-Soliton/Codes/FK_Chain/runs/stage03_transition"))
    parser.add_argument("--out", type=Path, default=ROOT/"runs/stage04_phason_pinning/validation/controls")
    args = parser.parse_args()
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    started, checks = time.perf_counter(), []
    analytic = exact_controls(out, checks)
    analytic.update(diffraction_controls(out, checks))
    character_controls(checks)
    saved = saved_reference(args.source_run.resolve(), out, checks)
    passed = sum(c["passed"] for c in checks)
    result = dict(schema_version=1, created_utc=datetime.now(timezone.utc).isoformat(),
                  checks=checks, analytic=analytic, saved_reference=saved,
                  summary=dict(check_count=len(checks), passed_check_count=passed,
                               failed_check_count=len(checks)-passed, all_passed=passed == len(checks),
                               wall_seconds=time.perf_counter()-started,
                               scope="Analytic harmonic/physical-diffraction controls and immutable saved Stage 3 reference; no minimization, lifetime measurement or critical-window fit."),
                  environment=dict(python=sys.version, numpy=np.__version__, scipy=scipy.__version__, platform=platform.platform()),
                  source_sha256={str(p.relative_to(ROOT)): sha(p) for p in [Path(__file__), ROOT/"analysis/phason_modes.py", ROOT/"analysis/structure_factor.py", PARENT/"analysis/hessian_backends.py"]})
    write_json(out/"controls.json", result)
    print(json.dumps(result["summary"], indent=2))
    for item in checks:
        if not item["passed"]:
            print("FAILED", json.dumps(item))
    if passed != len(checks):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
