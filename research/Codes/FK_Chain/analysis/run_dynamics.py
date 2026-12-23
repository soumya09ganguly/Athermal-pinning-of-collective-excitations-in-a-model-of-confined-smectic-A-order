#!/usr/bin/env python3
"""Recorded, conservative FK dynamics with validation and reproducible movies.

The C integrators evolve every trajectory. Python prepares small normal-mode
excitations, independently checks saved states, and renders recorded samples.
"""
from __future__ import annotations
import os
for _key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_key] = "1"
import argparse
import datetime as dt
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
import numpy as np
from stage02_physics import evaluate, hessian

os.environ.setdefault("MPLCONFIGDIR", "/tmp/fk-matplotlib-cache")

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, data):
    Path(path).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


def write_state(path, u, v=None):
    columns = (np.arange(len(u)), u) if v is None else (np.arange(len(u)), u, v)
    np.savetxt(path, np.column_stack(columns), delimiter=",", comments="",
               header="index,u" if v is None else "index,u,v",
               fmt=["%d"] + ["%.17g"] * (len(columns)-1))


def excitation_energy(u, v, equilibrium, j, g, delta):
    """H(u,v)-H(u*,0), avoiding subtraction of nearly equal total energies."""
    ld = np.longdouble
    x = np.asarray(u, dtype=ld)
    ref = np.asarray(equilibrium, dtype=ld)
    vel = np.asarray(v, dtype=ld)
    du = np.roll(x, -1, axis=-1)-x
    du[..., -1] += j
    dr = np.roll(ref, -1)-ref
    dr[-1] += j
    spring = ld(.5)*np.sum((du-dr)*(du+dr-2*ld(delta)), axis=-1)
    pi = np.arccos(ld(-1))
    # sin^2(a)-sin^2(b) = sin(a+b) sin(a-b), evaluated in long double.
    substrate = 2*ld(g)*np.sum(np.sin(pi*(x+ref))*np.sin(pi*(x-ref)), axis=-1)
    kinetic = ld(.5)*np.sum(vel*vel, axis=-1)
    return np.asarray(spring+substrate+kinetic, dtype=float)


def fit_frequency(t, q, prediction):
    """Continuous-frequency least squares; no three-period FFT-bin estimate."""
    def fit(w):
        a = np.column_stack((np.ones_like(t), np.cos(w*t), np.sin(w*t)))
        c = np.linalg.lstsq(a, q, rcond=None)[0]
        residual = q-a@c
        return float(residual@residual), c
    grid = np.linspace(.98*prediction, 1.02*prediction, 81)
    idx = int(np.argmin([fit(w)[0] for w in grid]))
    if idx in (0, len(grid)-1):
        raise ValueError("Frequency minimum is outside the fit bracket")
    lo, hi = grid[idx-1], grid[idx+1]
    ratio = (math.sqrt(5)-1)/2
    a, b = hi-ratio*(hi-lo), lo+ratio*(hi-lo)
    fa, fb = fit(a)[0], fit(b)[0]
    for _ in range(65):
        if fa < fb:
            hi, b, fb = b, a, fa
            a = hi-ratio*(hi-lo)
            fa = fit(a)[0]
        else:
            lo, a, fa = a, b, fb
            b = lo+ratio*(hi-lo)
            fb = fit(b)[0]
    w = (lo+hi)/2
    sse, c = fit(w)
    return {"omega_fitted": float(w), "relative_frequency_shift": float(w/prediction-1),
            "fit_rms_over_amplitude": float(np.sqrt(sse/len(t))),
            "fit_offset": float(c[0]), "fit_cosine": float(c[1]), "fit_sine": float(c[2])}


def run_trajectory(case_dir, name, eq, mode, params, amplitude, step, steps, stride, method):
    out = case_dir/name
    out.mkdir()
    initial = case_dir/(name+"_initial.csv")
    write_state(initial, eq+amplitude*mode, np.zeros_like(eq))
    command = [str(ROOT/"build/fk_dynamics"), "--n", str(len(eq)), "--j", str(params["j"]),
               "--g", str(params["g"]), "--delta", str(params["delta"]), "--dt", str(step),
               "--steps", str(steps), "--save-every", str(stride), "--method", method,
               "--input", str(initial), "--output", str(out)]
    with (case_dir/(name+".log")).open("w") as log:
        subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, check=True)
    meta = json.loads((out/"result.json").read_text())
    if not meta["success"] or meta["completed_steps"] != steps:
        raise RuntimeError("C driver did not complete")
    endian = "<" if meta["trajectory"]["byte_order"] == "little" else ">"
    raw = np.fromfile(out/"trajectory.bin", dtype=endian+"f8")
    raw = raw.reshape(meta["trajectory"]["shape"])
    times = np.arange(meta["frames"])*step*stride
    u, v = raw[:, :, 0], raw[:, :, 1]
    eta = u-eq
    norm2 = mode@mode
    q = (eta@mode)/(amplitude*norm2)
    orthogonal = eta-amplitude*q[:, None]*mode
    ex_energy = excitation_energy(u, v, eq, params["j"], params["g"], params["delta"])
    if ex_energy[0] <= 0:
        raise ValueError("Nonpositive initial excitation energy")
    energy_drift = (ex_energy-ex_energy[0])/ex_energy[0]
    fit = fit_frequency(times, q, params["omega_mode"])
    summary = {"name": name, "amplitude": amplitude, "dt": step, "method": method,
               "steps": steps, "frames": len(times), "final_time": float(times[-1]),
               "sample_interval": step*stride,
               "initial_excitation_energy": float(ex_energy[0]),
               "harmonic_excitation_energy": float(.5*params["lambda_mode"]*amplitude**2*norm2),
               "max_relative_excitation_energy_drift": float(np.max(np.abs(energy_drift))),
               "max_orthogonal_displacement_over_mode_norm": float(np.max(np.linalg.norm(orthogonal, axis=1))/(amplitude*np.sqrt(norm2))),
               "max_harmonic_projection_difference": float(np.max(np.abs(q-np.cos(params["omega_mode"]*times)))),
               "frequency_fit": fit, "command": command}
    np.savez_compressed(out/"trajectory.npz", time=times, u=u, v=v, equilibrium=eq, mode=mode,
                        projection=q, excitation_energy=ex_energy, relative_energy_drift=energy_drift)
    # The portable archive must reproduce every raw C binary64 state bit for bit.
    with np.load(out/"trajectory.npz") as saved:
        if not np.array_equal(saved["u"], u) or not np.array_equal(saved["v"], v):
            raise RuntimeError("Lossless trajectory archive verification failed")
    np.savetxt(out/"mode_diagnostics.csv", np.column_stack((times,q,ex_energy,energy_drift)),
               delimiter=",", header="time,projection_over_amplitude,excitation_energy,relative_energy_drift", comments="")
    write_json(out/"analysis.json", summary)
    return summary, times, u, v


def run_case(out, spec, cfg, reference_root):
    name, n, j, g = spec["name"], cfg["n"], spec["j"], cfg["g"]
    case_dir = out/name
    case_dir.mkdir()
    source_hash = None
    if spec["source"] is None:
        eq = np.zeros(n)
    else:
        source = reference_root/spec["source"]
        source_hash = sha(source)
        shutil.copyfile(source, case_dir/"source_equilibrium.csv")
        data = np.genfromtxt(source, delimiter=",", names=True)
        if len(data) != n or not np.array_equal(data["index"], np.arange(n)):
            raise ValueError("Saved equilibrium size/order mismatch")
        seed = data["u"]
        write_state(case_dir/"refinement_input.csv", seed)
        refined = case_dir/"equilibrium_refinement"
        refined.mkdir()
        cmd = [str(ROOT/"build/fk_equilibrium"), "--n", str(n), "--j", str(j),
               "--g", str(g), "--delta", str(cfg["delta"]), "--input", str(case_dir/"refinement_input.csv"),
               "--output", str(refined), "--tolerance", str(cfg["force_tolerance"]),
               "--max-iterations", "20000", "--history", "12"]
        with (case_dir/"equilibrium_refinement.log").open("w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        eq = np.genfromtxt(refined/"final.csv", delimiter=",", names=True)["u"]
    state = evaluate(eq, j, g, cfg["delta"])
    H = hessian(eq, j, g)
    eigenvalues, eigenvectors = np.linalg.eigh(H)
    if j == 0:
        k = spec["wave_number_index"]
        mode = np.cos(2*np.pi*k*np.arange(n)/n)
        lam = float(4*np.sin(np.pi*k/n)**2+4*np.pi**2*g)
    else:
        lam = float(eigenvalues[0])
        mode = eigenvectors[:, 0]
        if mode.sum() < 0:
            mode = -mode
        mode = mode/np.max(np.abs(mode))
    if lam <= 0:
        raise ValueError("A stable positive-curvature mode is required")
    omega, period = math.sqrt(lam), 2*math.pi/math.sqrt(lam)
    params = {"n": n, "j": j, "g": g, "delta": cfg["delta"], "case_title": spec["title"],
              "amplitude": cfg["amplitude"], "lambda_mode": lam, "omega_mode": omega,
              "period_mode": period, "dt": cfg["dt"], "method": "rk4",
              "filling": n/(n+j), "source": spec["source"], "source_sha256": source_hash,
              "equilibrium_max_force": state["max_force"],
              "projected_equilibrium_bias_over_amplitude": float(abs(mode@state["force"])/(lam*(mode@mode)*cfg["amplitude"])),
              "mode_residual_l2": float(np.linalg.norm(H@mode-lam*mode)/np.linalg.norm(mode)),
              "lowest_eigenvalues": eigenvalues[:10].tolist()}
    write_state(case_dir/"equilibrium.csv", eq)
    np.savez_compressed(case_dir/"eigensystem.npz", eigenvalues=eigenvalues, eigenvectors=eigenvectors, excited_mode=mode)
    # Integer step counts, with identical saved times for all comparisons.
    stride = round(spec["save_interval"]/cfg["dt"])
    fine_stride = round(spec["save_interval"]/cfg["refined_dt"])
    frames_minus_one = math.ceil(cfg["duration_periods"]*period/spec["save_interval"])
    steps, fine_steps = frames_minus_one*stride, frames_minus_one*fine_stride
    a = cfg["amplitude"]
    base = run_trajectory(case_dir,"rk4",eq,mode,params,a,cfg["dt"],steps,stride,"rk4")
    fine = run_trajectory(case_dir,"rk4_fine",eq,mode,params,a,cfg["refined_dt"],fine_steps,fine_stride,"rk4")
    half = run_trajectory(case_dir,"half_amplitude",eq,mode,params,a/2,cfg["dt"],steps,stride,"rk4")
    verlet = run_trajectory(case_dir,"verlet",eq,mode,params,a,cfg["refined_dt"],fine_steps,fine_stride,"verlet")
    if not all(np.allclose(base[1], other[1], rtol=0, atol=1e-12) for other in (fine,half,verlet)):
        raise ValueError("Saved times do not align")
    params["trajectories"] = {r[0]["name"]: r[0] for r in (base,fine,half,verlet)}
    params["max_rk4_timestep_difference_over_amplitude"] = float(np.max(np.abs(base[2]-fine[2]))/a)
    params["max_verlet_difference_over_amplitude"] = float(np.max(np.abs(fine[2]-verlet[2]))/a)
    params["max_amplitude_scaling_difference"] = float(np.max(np.abs((base[2]-eq)/a-(half[2]-eq)/(a/2))))
    # Independent saved-state energy and force cross-checks against C diagnostics.
    diagnostic = np.genfromtxt(case_dir/"rk4/diagnostics.csv", delimiter=",", names=True)
    sample = np.unique(np.linspace(0,len(base[1])-1,13).astype(int))
    discrepancies = []
    for frame in sample:
        independent = evaluate(base[2][frame], j, g, cfg["delta"])
        discrepancies.append([abs(independent["energy"]-diagnostic["potential"][frame]),
                              abs(independent["max_force"]-diagnostic["max_abs_force"][frame])])
    params["max_independent_potential_discrepancy"] = float(np.max(np.array(discrepancies)[:,0]))
    params["max_independent_force_discrepancy"] = float(np.max(np.array(discrepancies)[:,1]))
    # Check the continuous fit on an exact cosine sampled at the same times.
    params["synthetic_frequency_fit_relative_error"] = abs(fit_frequency(base[1],np.cos(omega*base[1]),omega)["relative_frequency_shift"])
    shutil.copyfile(case_dir/"rk4/trajectory.npz", case_dir/"trajectory.npz")
    write_json(case_dir/"summary.json", params)
    return params


def validate_config(c):
    if set(c) != {"schema_version","n","g","delta","amplitude","dt","refined_dt","duration_periods","force_tolerance","cases"}:
        raise ValueError("Unexpected/missing config fields")
    if c["schema_version"] != 1 or type(c["n"]) is not int or c["n"] < 2 or not c["cases"]:
        raise ValueError("Invalid schema/size/cases")
    for k in ("g","amplitude","dt","refined_dt","duration_periods","force_tolerance"):
        if not math.isfinite(c[k]) or c[k] <= 0:
            raise ValueError("Expected positive finite " + k)
    if not math.isfinite(c["delta"]):
        raise ValueError("Nonfinite delta")
    names = set()
    for s in c["cases"]:
        allowed = {"name","title","j","save_interval","source","wave_number_index"}
        if set(s)-allowed or not {"name","title","j","save_interval","source"} <= set(s):
            raise ValueError("Unexpected/missing case field")
        if s["name"] in names or not s["name"].replace("_", "").isalnum():
            raise ValueError("Invalid/duplicate case name")
        names.add(s["name"])
        if type(s["j"]) is not int or c["n"]+s["j"] <= 0 or not math.isfinite(s["save_interval"]) or s["save_interval"] <= 0:
            raise ValueError("Invalid case geometry/sampling")
        if s["j"] == 0:
            if s["source"] is not None or type(s.get("wave_number_index")) is not int or not 0 <= s["wave_number_index"] <= c["n"]//2:
                raise ValueError("The commensurate control requires a cosine mode and a null source")
        elif not isinstance(s["source"], str) or not s["source"] or "wave_number_index" in s:
            raise ValueError("A nonzero-winding case requires a saved equilibrium source")
        for h in (c["dt"], c["refined_dt"]):
            ratio = s["save_interval"]/h
            if ratio < 1 or not math.isclose(ratio, round(ratio), rel_tol=0, abs_tol=1e-10):
                raise ValueError("Save interval must be an integer number of both timesteps")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=ROOT/"configs/stage02_dynamics.json")
    parser.add_argument("--reference-root", type=Path, default=ROOT)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--skip-movies", action="store_true")
    args = parser.parse_args()
    config = json.loads(args.config.read_text())
    validate_config(config)
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    manifest = {"schema_version": 1, "created_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
                "status": "started", "command": sys.argv, "python": sys.version,
                "platform": platform.platform(), "numpy": np.__version__,
                "units": {"time":"sqrt(m/K)","length":"b","energy":"K b^2"}}
    manifest["longdouble_precision"] = {"bits":int(np.finfo(np.longdouble).bits),
                                        "epsilon":float(np.finfo(np.longdouble).eps),
                                        "precision_decimal_digits":int(np.finfo(np.longdouble).precision)}
    manifest["packages"] = {}
    for package in ("numpy","matplotlib","Pillow","imageio-ffmpeg"):
        try:
            manifest["packages"][package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            manifest["packages"][package] = None
    write_json(out/"config.json", config)
    sources = ["Makefile","src/fk.c","src/relax.c","src/equilibrium.c","src/dynamics.c","include/fk.h",
               "analysis/run_dynamics.py","analysis/plot_dynamics.py","analysis/stage02_physics.py",
               "analysis/report_dynamics.py",
               "configs/stage02_dynamics.json", "tests/test_dynamics_driver.py", "docs/DYNAMICS_GUIDE.md"]
    sources.append("requirements-movies.txt")
    manifest["source_sha256"] = {}
    for name in sources:
        path = ROOT/name
        if path.is_file():
            dest = out/"source"/name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path,dest)
            manifest["source_sha256"][name] = sha(path)
    try:
        with (out/"build.log").open("w") as log:
            subprocess.run(["make","build/fk_dynamics","build/fk_equilibrium"],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,check=True)
        manifest["executable_sha256"] = {name:sha(ROOT/"build"/name) for name in ("fk_dynamics","fk_equilibrium")}
        manifest["compiler"] = subprocess.run(["cc","--version"],capture_output=True,text=True,check=True).stdout.splitlines()[0]
        cases = [run_case(out,spec,config,args.reference_root.resolve()) for spec in config["cases"]]
        checks = []
        def check(case, label, value, limit):
            checks.append({"case":case,"check":label,"value":value,"limit":limit,"passed":bool(value<=limit)})
        for s in cases:
            name = next(k["name"] for k in config["cases"] if k["title"] == s["case_title"])
            for label, limit in [("equilibrium_max_force",1e-12),("projected_equilibrium_bias_over_amplitude",1e-5),
                                 ("mode_residual_l2",1e-11),("max_rk4_timestep_difference_over_amplitude",1e-5),
                                 ("max_verlet_difference_over_amplitude",.002),("max_amplitude_scaling_difference",.02),
                                 ("max_independent_potential_discrepancy",1e-12),("max_independent_force_discrepancy",1e-12),
                                 ("synthetic_frequency_fit_relative_error",1e-8)]:
                check(name,label,s[label],limit)
            for key, trajectory in s["trajectories"].items():
                check(name,key+"_energy_drift",trajectory["max_relative_excitation_energy_drift"],.001)
                check(name,key+"_frequency_relative_shift",abs(trajectory["frequency_fit"]["relative_frequency_shift"]),.002)
        write_json(out/"checks.json", {"checks":checks,"passed":sum(x["passed"] for x in checks),"total":len(checks)})
        write_json(out/"results.json", {"cases":cases})
        if not all(c["passed"] for c in checks):
            raise RuntimeError("Dynamics checks failed; results retained for diagnosis")
        from plot_dynamics import render_case
        for spec in config["cases"]:
            render_case(out/spec["name"], make_movie=not args.skip_movies)
        from report_dynamics import build_report
        build_report(out)
        manifest["status"] = "complete"
    except Exception as exc:
        manifest["status"] = "incomplete"
        manifest["error"] = str(exc)
        raise
    finally:
        manifest["wall_seconds"] = time.perf_counter()-started
        manifest["artifacts_sha256"] = {str(p.relative_to(out)):sha(p) for p in sorted(out.rglob("*"))
                                          if p.is_file() and p.name != "provenance.json"}
        write_json(out/"provenance.json",manifest)
    print(f"Run complete: {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
