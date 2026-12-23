#!/usr/bin/env python3
"""Independently audit saved FK dynamics, binary archives and movie metadata.

Usage: python analysis/audit_dynamics.py RUN_DIRECTORY [--output JSON]
NumPy is required. Pillow and imageio-ffmpeg enable optional encoded-movie
checks. This script does not import the simulation runner or its physics code.
"""
from __future__ import annotations

import os
for _key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_key] = "1"
import argparse
import datetime as datetime
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

LD = np.longdouble
PI = np.arccos(LD(-1))


def load_json(path):
    return json.loads(Path(path).read_text())


def digest(path):
    result = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            result.update(block)
    return result.hexdigest()


def strain(u, j):
    out = np.roll(u, -1, axis=-1) - u
    out[..., -1] += j
    return out


def independent_force(u, j, g):
    du = strain(np.asarray(u, dtype=LD), j)
    return du - np.roll(du, 1, axis=-1) - 2 * PI * LD(g) * np.sin(2 * PI * u)


def independent_excitation(u, v, equilibrium, j, g, delta):
    """Taylor-rearranged exact energy change, independent of runner's identity.

    Keep the residual equilibrium gradient explicitly. The substrate remainder
    sin(phi)-phi is summed as a convergent series for |phi|<.05; its neglected
    term is below 3e-27 there. This avoids cancellation along the very soft mode.
    """
    u, v, eq = (np.asarray(a, dtype=LD) for a in (u, v, equilibrium))
    eta = u - eq
    deta = strain(eta, 0)
    gradient = -independent_force(eq, j, g)
    theta, phi = 2 * PI * eq, 2 * PI * eta
    remainder = np.sin(phi) - phi
    small = np.abs(phi) < LD("0.05")
    z = phi[small]
    remainder[small] = (-z**3 / 6 + z**5 / 120 - z**7 / 5040
                        + z**9 / 362880 - z**11 / 39916800)
    # delta drops out of the gradient at fixed j; its total energy contribution
    # to U(u)-U(eq) is identically zero because sum(deta)=0.
    linear = np.sum(gradient * eta, axis=-1)
    spring_kinetic = LD("0.5") * np.sum(deta*deta + v*v, axis=-1)
    substrate = LD(g) * np.sum(2 * np.cos(theta) * np.sin(phi/2)**2
                               + np.sin(theta) * remainder, axis=-1)
    return linear + spring_kinetic + substrate


def bit_equal(first, second):
    return (first.shape == second.shape
            and np.array_equal(np.asarray(first, dtype="=f8").view("=u8"),
                               np.asarray(second, dtype="=f8").view("=u8")))


def zero_crossing_frequency(times, values):
    indices = np.flatnonzero(values[:-1]*values[1:] < 0)
    if len(indices) < 4:
        raise ValueError("Insufficient zero crossings for independent frequency check")
    crossing = (times[indices] - values[indices]
                * (times[indices+1]-times[indices])
                / (values[indices+1]-values[indices]))
    half_period = np.polyfit(np.arange(len(crossing)), crossing, 1)[0]
    return float(np.pi/half_period)


def audit(run, output):
    checks, metrics, optional = [], {}, []

    def check(name, ok, **details):
        checks.append({"check": name, "passed": bool(ok), **details})

    def bounded(name, value, limit):
        check(name, np.isfinite(value) and value <= limit,
              value=float(value), limit=float(limit))

    provenance = load_json(run/"provenance.json")
    check("provenance completed", provenance["status"] == "complete")
    artifact_failures = []
    for relative, expected in provenance.get("artifacts_sha256", {}).items():
        path = run/relative
        if not path.is_file() or digest(path) != expected:
            artifact_failures.append(relative)
    check("declared artifact SHA256 values", not artifact_failures,
          count=len(provenance.get("artifacts_sha256", {})), failures=artifact_failures)
    source_failures = []
    for relative, expected in provenance.get("source_sha256", {}).items():
        path = run/"source"/relative
        if not path.is_file() or digest(path) != expected:
            source_failures.append(relative)
    check("archived source SHA256 values", not source_failures,
          count=len(provenance.get("source_sha256", {})), failures=source_failures)

    config = load_json(run/"config.json")
    for spec in config["cases"]:
        name = spec["name"]
        folder = run/name
        summary = load_json(folder/"summary.json")
        n, j, g, delta = (summary[k] for k in ("n", "j", "g", "delta"))
        eq = np.genfromtxt(folder/"equilibrium.csv", delimiter=",", names=True)["u"]
        with np.load(folder/"eigensystem.npz") as eig:
            mode = eig["excited_mode"].copy()
            vectors = eig["eigenvectors"].copy()
            eigenvalues = eig["eigenvalues"].copy()
        lam, omega = summary["lambda_mode"], summary["omega_mode"]
        diagonal = 2 + 4*np.pi**2*g*np.cos(2*np.pi*eq)
        hmode = diagonal*mode - np.roll(mode, 1) - np.roll(mode, -1)
        residual = np.linalg.norm(hmode-lam*mode)/np.linalg.norm(mode)
        bounded(name+": mode max normalization", abs(np.max(np.abs(mode))-1), 2e-14)
        bounded(name+": Hessian mode residual", residual, 1e-11)
        bounded(name+": eigensystem orthogonality", np.max(np.abs(vectors.T@vectors-np.eye(n))), 2e-12)
        check(name+": positive lowest curvature", eigenvalues[0] > 0, value=float(eigenvalues[0]))
        bounded(name+": equilibrium force", np.max(np.abs(independent_force(eq,j,g))), 1e-12)
        bounded(name+": frequency matches curvature", abs(omega*omega/lam-1), 1e-14)
        if j == 0:
            k = spec["wave_number_index"]
            analytic = 4*np.sin(np.pi*k/n)**2 + 4*np.pi**2*g
            bounded(name+": analytic commensurate dispersion", abs(lam/analytic-1), 1e-14)
        else:
            check(name+": coherent lowest mode sign", np.min(mode) >= -1e-9,
                  minimum=float(np.min(mode)))
        case_metrics = {"mode_norm_squared": float(mode@mode),
                        "lambda_mode": lam, "omega_mode": omega,
                        "mode_residual_l2": float(residual), "trajectories": {}}
        if summary.get("source_sha256"):
            check(name+": saved equilibrium source SHA256",
                  digest(folder/"source_equilibrium.csv") == summary["source_sha256"])

        base_data = None
        for trajectory, stated in summary["trajectories"].items():
            prefix = name+"/"+trajectory
            path = folder/trajectory
            metadata = load_json(path/"result.json")
            binary = metadata["trajectory"]
            check(prefix+": binary schema",
                  binary["dtype"] == "float64" and binary["byte_order"] in ("little","big")
                  and binary["order"] == "C" and binary["columns"] == ["u","v"]
                  and binary["header_bytes"] == 0)
            endian = "<" if binary["byte_order"] == "little" else ">"
            raw = np.fromfile(path/binary["file"], dtype=endian+"f8")
            expected_shape = [metadata["frames"], n, 2]
            check(prefix+": binary shape and byte count",
                  binary["shape"] == expected_shape and raw.size == math.prod(expected_shape))
            raw = raw.reshape(expected_shape)
            check(prefix+": successful full finite trajectory",
                  metadata["success"] and np.all(np.isfinite(raw))
                  and metadata["completed_steps"] == metadata["requested_steps"]
                  and metadata["frames"] == 1+metadata["completed_steps"]//metadata["save_every"])
            diagnostic = np.genfromtxt(path/"diagnostics.csv", delimiter=",", names=True)
            expected_time = np.arange(metadata["frames"])*metadata["save_every"]*metadata["dt"]
            bounded(prefix+": diagnostic time schedule", np.max(abs(diagnostic["time"]-expected_time)), 2e-12)
            initial = np.genfromtxt(folder/(trajectory+"_initial.csv"), delimiter=",", names=True)
            check(prefix+": initial state preserved",
                  bit_equal(raw[0,:,0], initial["u"]) and bit_equal(raw[0,:,1],initial["v"]))
            with np.load(path/"trajectory.npz") as data:
                u, v, times = raw[:,:,0], raw[:,:,1], data["time"].copy()
                check(prefix+": NPZ reproduces binary bits", bit_equal(data["u"],u) and bit_equal(data["v"],v))
                bounded(prefix+": NPZ time schedule", np.max(abs(times-expected_time)), 2e-12)
                amplitude = stated["amplitude"]
                projection = (u-eq)@mode/(amplitude*(mode@mode))
                bounded(prefix+": stored projection", np.max(abs(projection-data["projection"])), 2e-12)
                energy = independent_excitation(u,v,eq,j,g,delta)
                check(prefix+": positive initial excitation energy", energy[0] > 0, value=float(energy[0]))
                bounded(prefix+": independently rearranged excitation energy",
                        np.max(abs(energy-data["excitation_energy"]))/energy[0], 1e-9)
                drift = np.max(abs(energy-energy[0]))/energy[0]
                bounded(prefix+": independent excitation energy drift", drift, 1e-3)
                # Recompute all saved nonlinear forces, rather than a subset.
                forces = independent_force(np.asarray(u,dtype=LD),j,g)
                bounded(prefix+": independent nonlinear force diagnostics",
                        np.max(abs(np.max(abs(forces),axis=1)-diagnostic["max_abs_force"])), 1e-12)
                long_u, long_v = np.asarray(u,dtype=LD), np.asarray(v,dtype=LD)
                potential = (LD("0.5")*np.sum((strain(long_u,j)-LD(delta))**2,axis=1)
                             + 2*LD(g)*np.sum(np.sin(PI*long_u)**2,axis=1))
                kinetic = LD("0.5")*np.sum(long_v*long_v,axis=1)
                bounded(prefix+": independent potential diagnostics",
                        np.max(abs(potential-diagnostic["potential"])),1e-12)
                bounded(prefix+": independent kinetic and total diagnostics",
                        max(np.max(abs(kinetic-diagnostic["kinetic"])),
                            np.max(abs(potential+kinetic-diagnostic["total"]))),1e-12)
                measured = zero_crossing_frequency(times,projection)
                fitted = stated["frequency_fit"]["omega_fitted"]
                bounded(prefix+": zero-crossing versus fitted frequency", abs(measured/fitted-1), 2e-5)
                bounded(prefix+": measured finite-amplitude frequency shift", abs(measured/omega-1), 2e-3)
                nonlinear_force = (independent_force(np.asarray(u[0],dtype=LD),j,g)
                                   - independent_force(eq,j,g) + lam*amplitude*mode)
                case_metrics["trajectories"][trajectory] = {
                    "independent_initial_excitation_energy": float(energy[0]),
                    "quadratic_excitation_energy": float(.5*lam*amplitude**2*(mode@mode)),
                    "relative_energy_above_quadratic": float(energy[0]/(.5*lam*amplitude**2*(mode@mode))-1),
                    "independent_relative_energy_drift": float(drift),
                    "zero_crossing_frequency": measured,
                    "fitted_frequency": fitted,
                    "initial_nonlinear_force_max_over_soft_linear_force": float(np.max(abs(nonlinear_force))/(lam*amplitude))}
                if trajectory == "rk4":
                    base_data = (times.copy(),u.copy(),v.copy())
        with np.load(folder/"trajectory.npz") as presented:
            check(name+": presented movie archive is baseline C trajectory",
                  bit_equal(presented["u"],base_data[1]) and bit_equal(presented["v"],base_data[2]))

        movie_file = folder/"movie_metadata.json"
        if movie_file.is_file():
            movie = load_json(movie_file)
            indices = np.asarray(movie["saved_frame_indices"],dtype=int)
            check(name+": movie selects ordered saved frames",
                  len(indices)>1 and indices[0]==0 and indices[-1]==len(base_data[0])-1
                  and np.all(np.diff(indices)>0))
            bounded(name+": movie reduced-time metadata",
                    np.max(abs(np.asarray(movie["saved_frame_times"])-base_data[0][indices])), 2e-12)
            for kind, relative in movie.get("paths",{}).items():
                if kind == "gif":
                    try:
                        from PIL import Image
                    except ImportError:
                        optional.append(name+": GIF encoding check skipped; Pillow unavailable")
                        continue
                    with Image.open(folder/relative) as image:
                        frame_count, milliseconds = image.n_frames, 0
                        for frame in range(frame_count):
                            image.seek(frame)
                            milliseconds += image.info.get("duration",0)
                    seconds = milliseconds/1000
                elif kind == "mp4":
                    try:
                        import imageio_ffmpeg
                    except ImportError:
                        optional.append(name+": MP4 encoding check skipped; imageio-ffmpeg unavailable")
                        continue
                    reader = imageio_ffmpeg.read_frames(str(folder/relative))
                    meta = next(reader)
                    frame_count = sum(1 for _frame in reader)
                    seconds = frame_count/meta["fps"]
                else:
                    continue
                check(name+": "+kind+" decoded frame count", frame_count==len(indices),
                      value=frame_count, expected=len(indices))
                intended = movie.get(kind+"_actual_playback_seconds",
                           movie.get("encoded_playback_seconds",{}).get(kind,movie["playback_seconds"]))
                bounded(name+": "+kind+" encoded duration metadata", abs(seconds-intended), 0.011)
                case_metrics[kind+"_decoded_frames"] = frame_count
                case_metrics[kind+"_encoded_seconds"] = seconds
        metrics[name] = case_metrics

    report = {"schema":"fk-dynamics-independent-audit-v1",
              "created_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "run_directory":str(run), "script_sha256":digest(__file__),
              "passed":sum(c["passed"] for c in checks), "total":len(checks),
              "checks":checks, "metrics":metrics, "optional_checks":optional,
              "interpretation":"Tolerances are engineering screens, not frequency uncertainty bounds. "
              "Finite-amplitude soft-mode excitations include higher-order energy and orthogonal phonons. "
              "These fixed-winding trajectories do not determine transition order or establish a gapless phason."}
    output.parent.mkdir(parents=True,exist_ok=True)
    output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(f"{report['passed']}/{report['total']} independent audit checks passed: {output}")
    for item in checks:
        if not item["passed"]:
            print("FAIL "+json.dumps(item))
    return 0 if report["passed"]==report["total"] else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory",type=Path)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    run = args.run_directory.resolve()
    return audit(run,args.output or run/"qa/independent_audit.json")


if __name__ == "__main__":
    sys.exit(main())
