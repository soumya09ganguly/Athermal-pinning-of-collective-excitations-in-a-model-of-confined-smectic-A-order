#!/usr/bin/env python3
"""Reproducible FP64 Hessian backend campaign; does not relax or evolve a chain.

Frozen states may also be repeated exactly with their winding shifts to obtain
larger heterogeneous benchmark matrices. Such repetitions are computational
inputs, not independently relaxed larger cells or correlation evidence.

Each timed task starts from a resident frozen float64 displacement array and
includes force reconstruction, backend assembly/solve/backend checks, and our
independent O(N k) validation. Disk I/O and plotting are deliberately outside the
timed task. Warm calls use persistent loaded libraries/GPU context. All initial
calls, warmups, and timed repetitions are retained, including unsuccessful calls.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time
import traceback

# The benchmark specifies one host numerical thread per process before imports.
for _key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_key] = "1"

import numpy as np

HERE = Path(__file__).resolve().parent
DEFAULT_CONFIG = HERE.parent / "configs" / "hessian_benchmark.json"


def _jsonable(value):
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, (np.integer, np.floating)):
        return value.item()
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


def write_json(path, value):
    Path(path).write_text(json.dumps(_jsonable(value), indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _match(row, selector):
    for key, value in selector.items():
        if key not in row:
            return False
        if key in ("g", "N", "j", "M"):
            if float(row[key]) != float(value):
                return False
        elif row[key] != str(value):
            return False
    return True


def _case_id(text):
    if not text or any(c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-" for c in text):
        raise ValueError(f"Unsafe case identifier {text!r}")
    return text


def prepare_cases(config, source_project, out):
    cases, inputs = [], out / "inputs"
    inputs.mkdir()
    sizes = list(dict.fromkeys([2] + list(config["control_sizes"])))
    g = float(config["control_strength"])
    for n in sizes:
        if not isinstance(n, int) or n < 2:
            raise ValueError("control_sizes must contain integer N >= 2")
        for family, strength in (("free", 0.), ("commensurate", g)):
            cases.append({"id": f"{family}_N{n}", "kind": "analytic_control", "family": family,
                          "N": n, "j": 0, "g": strength, "u": np.zeros(n),
                          "expected_shift": 4 * np.pi**2 * strength,
                          "expected_classification": "soft_unresolved" if strength == 0 else "positive_curvature"})
    n = min(config["control_sizes"])
    cases.append({"id": f"unstable_uniform_N{n}", "kind": "analytic_control", "family": "unstable_uniform",
                  "N": n, "j": 0, "g": g, "u": np.full(n, .5),
                  "expected_shift": -4 * np.pi**2 * g, "expected_classification": "unstable"})
    table_hashes = {}
    for spec in config.get("frozen_states", []):
        identifier = _case_id(spec["id"])
        table = (source_project / spec["table"]).resolve()
        table_hashes[str(table)] = sha256(table)
        with table.open(newline="", encoding="utf-8-sig") as handle:
            matches = [r for r in csv.DictReader(handle) if _match(r, spec["selector"])]
        if len(matches) != 1:
            raise ValueError(f"Expected one match for {identifier}, found {len(matches)}")
        row = matches[0]
        # Stage 2 table state paths are relative to the campaign, not tables/.
        state = (table.parent.parent / row["state_path"]).resolve()
        repeat = spec.get("repeat", 1)
        if isinstance(repeat, bool) or not isinstance(repeat, int) or repeat < 1:
            raise ValueError("repeat must be a positive integer")
        target = inputs / (f"{identifier}__base.csv" if repeat > 1 else f"{identifier}.csv")
        shutil.copy2(state, target)
        if sha256(state) != sha256(target):
            raise RuntimeError("Frozen input copy failed hash comparison")
        data = np.genfromtxt(target, delimiter=",", names=True, encoding="utf-8")
        u = np.asarray(data["u"], dtype=np.float64)
        if u.ndim != 1 or len(u) != int(row["N"]) or not np.all(np.isfinite(u)):
            raise ValueError(f"Invalid state {state}")
        case = {"id": identifier, "kind": "frozen_stage02", "family": "frozen",
                "N": len(u), "j": int(row["j"]), "g": float(row["g"]), "u": u,
                "source_path": str(state), "source_sha256": sha256(state),
                "input_path": str(target.relative_to(out)), "source_table": str(table),
                "source_row": row, "expected_classification": row["stability"]}
        if repeat > 1:
            base_n, base_j = len(u), int(row["j"])
            repeated_u = np.concatenate([u + block * base_j for block in range(repeat)])
            repeated_path = inputs / f"{identifier}.npz"
            np.savez_compressed(repeated_path, u=repeated_u, j=repeat * base_j,
                                g=case["g"], repeat=repeat, base_N=base_n, base_j=base_j)
            case.update({"kind": "frozen_repeated_stage02", "family": "frozen_repeated",
                         "N": repeat * base_n, "j": repeat * base_j, "u": repeated_u,
                         "input_path": str(repeated_path.relative_to(out)),
                         "input_sha256": sha256(repeated_path),
                         "base_input_path": str(target.relative_to(out)),
                         "base_input_sha256": sha256(target),
                         "repeat": repeat, "base_N": base_n, "base_j": base_j,
                         "transform": "u_new = concatenate(u_base + r*base_j for r in range(repeat)); N_new=repeat*base_N; j_new=repeat*base_j",
                         "transform_note": "Exact twisted repetition for computational benchmarking; not an independently relaxed larger cell and not evidence for critical correlations."})
        cases.append(case)
    if len({c["id"] for c in cases}) != len(cases):
        raise ValueError("Duplicate case identifiers")
    for case in cases:
        if case["kind"] == "analytic_control":
            target = inputs / f"{case['id']}.npz"
            np.savez_compressed(target, u=case["u"], j=case["j"], g=case["g"])
            case["input_path"] = str(target.relative_to(out))
            case["input_sha256"] = sha256(target)
    write_json(out / "cases.json", [{k: v for k, v in c.items() if k != "u"} for c in cases])
    write_json(out / "source_table_hashes.json", table_hashes)
    return cases


def independent_force(case):
    u = case["u"]
    du = np.roll(u, -1) - u
    du[-1] += case["j"]
    phase = u - np.rint(u)
    force = du - np.roll(du, 1) - 2 * np.pi * case["g"] * np.sin(2 * np.pi * phase)
    return float(np.max(np.abs(force)))


def independent_metrics(case, values, vectors):
    """Apply each physical spring twice; also correct at the two-site ring."""
    values = np.asarray(values, dtype=np.float64)
    vectors = np.asarray(vectors, dtype=np.float64)
    if values.ndim != 1 or vectors.shape != (case["N"], len(values)):
        raise ValueError("Backend returned incompatible eigenpair shapes")
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(vectors)):
        raise ValueError("Backend returned nonfinite eigenpairs")
    if np.any(np.diff(values) < -1e-13):
        raise ValueError("Backend did not return algebraically sorted eigenvalues")
    phase = case["u"] - np.rint(case["u"])
    diagonal = 2 + 4 * np.pi**2 * case["g"] * np.cos(2 * np.pi * phase)
    applied = diagonal[:, None] * vectors - np.roll(vectors, 1, axis=0) - np.roll(vectors, -1, axis=0)
    residuals = np.linalg.norm(applied - vectors * values, axis=0)
    scale = float(np.max(np.abs(diagonal) + 2))
    residual = float(np.max(residuals))
    orth = float(np.max(np.abs(vectors.T @ vectors - np.eye(len(values)))))
    threshold = float(max(1e-9, 10 * residual, 32 * np.finfo(float).eps * case["N"] * max(1., scale)))
    classification = ("unstable" if values[0] < -threshold else
                      "positive_curvature" if values[0] > threshold else "soft_unresolved")
    return {"residual_max": residual, "scaled_residual": residual / max(1., scale),
            "residuals": residuals.tolist(), "orthogonality_error": orth,
            "operator_scale": scale, "classification": classification,
            "screening_threshold": threshold, "lambda_min": float(values[0])}


def cluster_comparison(reference, candidate, target_k, tolerance):
    """Compare complete low eigenspaces, including the cluster crossing k.

    Projector Frobenius distance ||Q Q^T - V V^T||_F is computed from the
    small overlap matrix, not by allocating an N-by-N projector.
    """
    rv, rq = reference
    cv, cq = candidate
    m = min(len(rv), len(cv))
    if m < min(target_k, len(rv)):
        raise ValueError("Candidate lacks requested low eigenpairs")
    end = min(target_k, m)
    while end < m and abs(rv[end] - rv[end - 1]) <= tolerance:
        end += 1
    # A cluster reaching the final guarded value cannot be certified complete.
    unresolved_boundary = end == m and m < rq.shape[0] and abs(rv[m - 1] - rv[m - 2]) <= tolerance
    groups, start = [], 0
    while start < end:
        stop = start + 1
        while stop < end and abs(rv[stop] - rv[stop - 1]) <= tolerance:
            stop += 1
        overlap = rq[:, start:stop].T @ cq[:, start:stop]
        # Orthogonal-complement residual avoids cancellation near identical spaces.
        singular = np.clip(np.linalg.svd(overlap, compute_uv=False), 0., 1.)
        complement = cq[:, start:stop] - rq[:, start:stop] @ overlap
        distance = math.sqrt(2.) * float(np.linalg.norm(complement, ord="fro"))
        groups.append({"start": start, "stop": stop, "rank": stop-start,
                       "projector_frobenius_distance": distance,
                       "smallest_overlap_singular_value": float(singular[-1])})
        start = stop
    return {"compared_rank": end, "cluster_boundary_unresolved": unresolved_boundary,
            "eigenvalue_error": float(np.max(np.abs(rv[:end] - cv[:end]))),
            "projector_distance": max(g["projector_frobenius_distance"] for g in groups),
            "clusters": groups}


def _versions():
    answer = {"python": sys.version, "numpy": np.__version__, "platform": platform.platform(),
              "processor": platform.processor(), "logical_cpus": os.cpu_count(),
              "thread_environment": {key: os.environ.get(key) for key in
                                     ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS")}}
    for package in ("scipy", "nvidia-cublas-cu12", "nvidia-cusolver-cu12", "nvidia-cuda-runtime-cu12", "matplotlib"):
        try:
            answer[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            answer[package] = None
    for executable in ("nvidia-smi", "/usr/lib/wsl/lib/nvidia-smi"):
        try:
            result = subprocess.run([executable, "--query-gpu=name,driver_version,memory.total,pstate", "--format=csv"],
                                    capture_output=True, text=True, timeout=10)
            if result.returncode == 0:
                answer["gpu_query"] = result.stdout.strip()
                break
        except (FileNotFoundError, subprocess.TimeoutExpired):
            pass
    try:
        from threadpoolctl import threadpool_info
        answer["threadpools"] = threadpool_info()
    except ImportError:
        pass
    return answer


def _stage_times(raw):
    """Normalize CPU and CUDA timing key conventions, preserving raw fields."""
    def take(*names):
        return sum(float(raw.get(n, 0.) or 0.) for n in names)
    return {"assembly_s": take("assembly_s", "assembly"),
            "solve_s": take("solve_s", "solve"),
            "transfer_s": take("transfer_s", "h2d_s", "d2h_s", "h2d", "d2h"),
            "backend_validation_s": take("validation_s", "validation"),
            "initialization_s": take("setup_s", "initialization_s", "initialization"),
            "backend_total_s": take("total_s", "total")}


def run_campaign(config_path, source_project, out, backends=None):
    out.mkdir(parents=True, exist_ok=False)
    (out / "RUNNING").write_text(datetime.now(timezone.utc).isoformat() + "\n")
    config = json.loads(config_path.read_text(encoding="utf-8"))
    if backends:
        config["backends"] = backends
    if "dense_cpu" not in config["backends"]:
        raise ValueError("dense_cpu must be included as the measured reference")
    # Dense reference must execute first for each case, regardless of JSON order.
    config["backends"] = ["dense_cpu"] + [b for b in config["backends"] if b != "dense_cpu"]
    if config["timed_repetitions"] < 1 or config["warmup_repetitions"] < 0:
        raise ValueError("Invalid repetition counts")
    write_json(out / "config_resolved.json", config)
    sources = out / "source_snapshot"
    sources.mkdir()
    for path in [HERE / "benchmark_hessian.py", HERE / "report_hessian_benchmark.py",
                 HERE / "hessian_backends.py", HERE / "hessian_gpu.py", config_path]:
        if path.is_file():
            shutil.copy2(path, sources / path.name)
    write_json(out / "source_hashes.json", {p.name: sha256(p) for p in sources.iterdir()})
    import_start = time.perf_counter()
    from hessian_backends import solve
    import_seconds = time.perf_counter() - import_start
    write_json(out / "environment.json", _versions())
    cases = prepare_cases(config, source_project, out)
    eigdir = out / "eigenpairs"
    eigdir.mkdir()
    records, summaries, first_use = [], [], set()
    thresholds = config["thresholds"]
    with (out / "records.jsonl").open("w", encoding="utf-8") as stream:
        for case in cases:
            reference = None
            for backend in config["backends"]:
                # A first-use call is measured separately and followed by warmups.
                phases = (["cold"] if backend not in first_use else []) + ["warmup"] * config["warmup_repetitions"] + ["timed"] * config["timed_repetitions"]
                successful = []
                for repetition, phase in enumerate(phases):
                    record = {"case_id": case["id"], "N": case["N"], "j": case["j"], "g": case["g"],
                              "family": case["family"], "kind": case["kind"], "backend": backend,
                              "phase": phase, "repetition": repetition}
                    begin = time.perf_counter()
                    try:
                        max_force = independent_force(case)
                        solve_start = time.perf_counter()
                        result = solve(case["u"], case["j"], case["g"], backend=backend,
                                       k=min(config["saved_eigenpairs"], case["N"]),
                                       guard=config["guard_eigenpairs"], tol=config["solver_tolerance"])
                        solve_wall = time.perf_counter() - solve_start
                        if result.get("status", "ok") not in ("ok", "success", "converged", 0, None):
                            raise RuntimeError(f"Backend status: {result.get('status')}")
                        values = np.asarray(result.get("validation_eigenvalues", result["eigenvalues"]), dtype=float)
                        vectors = np.asarray(result.get("validation_eigenvectors", result["eigenvectors"]), dtype=float)
                        check_start = time.perf_counter()
                        metrics = independent_metrics(case, values, vectors)
                        if backend == "dense_cpu" and reference is None:
                            reference = (values.copy(), vectors.copy())
                        comparison = cluster_comparison(reference, (values, vectors),
                                                        min(config["saved_eigenpairs"], case["N"]),
                                                        thresholds["cluster_absolute"])
                        analytic_error = None
                        if case["kind"] == "analytic_control":
                            exact = np.sort(4 * np.sin(np.pi * np.arange(case["N"]) / case["N"])**2 + case["expected_shift"])
                            analytic_error = float(np.max(np.abs(values - exact[:len(values)])))
                        checks = {"residual": metrics["scaled_residual"] <= thresholds["scaled_residual"],
                                  "orthogonality": metrics["orthogonality_error"] <= thresholds["orthogonality"],
                                  "dense_eigenvalues": comparison["eigenvalue_error"] <= thresholds["eigenvalue_absolute"],
                                  "cluster_projectors": comparison["projector_distance"] <= thresholds["projector_distance"],
                                  "complete_boundary_cluster": not comparison["cluster_boundary_unresolved"],
                                  "classification": metrics["classification"] == case["expected_classification"]}
                        if analytic_error is not None:
                            checks["analytic_eigenvalues"] = analytic_error <= thresholds["eigenvalue_absolute"]
                        if result.get("classification") is not None:
                            checks["backend_classification"] = result["classification"] == metrics["classification"]
                        record.update({"status": "ok", "max_force": max_force,
                                       "metrics": metrics, "comparison": comparison,
                                       "analytic_eigenvalue_error": analytic_error,
                                       "checks": checks, "validated": all(checks.values()),
                                       "independent_validation_s": time.perf_counter() - check_start,
                                       "solver_call_wall_s": solve_wall,
                                       "task_total_s": time.perf_counter() - begin,
                                       "timings_raw": result.get("timings_seconds", {}),
                                       "method": result.get("method", backend),
                                       "metadata": result.get("metadata", {}),
                                       "eigenvalues": values.tolist()})
                        record.update(_stage_times(record["timings_raw"]))
                        if phase == "timed":
                            successful.append(record)
                        # One representative array set per case/backend; scalar evidence for every repetition.
                        np.savez_compressed(eigdir / f"{case['id']}__{backend}.npz",
                                            u=case["u"], j=case["j"], g=case["g"],
                                            eigenvalues=values[:config["saved_eigenpairs"]],
                                            eigenvectors=vectors[:, :config["saved_eigenpairs"]],
                                            guarded_eigenvalues=values, guarded_eigenvectors=vectors,
                                            residuals=np.asarray(metrics["residuals"]))
                    except Exception as exc:
                        record.update({"status": "error", "validated": False,
                                       "task_total_s": time.perf_counter() - begin,
                                       "error": f"{type(exc).__name__}: {exc}",
                                       "traceback": traceback.format_exc()})
                    records.append(record)
                    stream.write(json.dumps(_jsonable(record), allow_nan=False) + "\n")
                    stream.flush()
                    print(json.dumps({k: record.get(k) for k in ("case_id", "backend", "phase", "status", "validated", "task_total_s", "error")}), flush=True)
                    first_use.add(backend)
                    if record["status"] == "error":
                        # Missing libraries or solver failures should not trigger identical repeats.
                        break
                if successful:
                    timed = successful
                    summary = {"case_id": case["id"], "N": case["N"], "j": case["j"], "g": case["g"],
                               "family": case["family"], "kind": case["kind"], "backend": backend,
                               "timed_repetitions": len(timed), "validated": all(r["validated"] for r in timed),
                               "classification": timed[-1]["metrics"]["classification"],
                               "lambda_min": timed[-1]["metrics"]["lambda_min"],
                               "max_scaled_residual": max(r["metrics"]["scaled_residual"] for r in timed),
                               "max_orthogonality_error": max(r["metrics"]["orthogonality_error"] for r in timed),
                               "max_eigenvalue_error": max(r["comparison"]["eigenvalue_error"] for r in timed),
                               "max_projector_distance": max(r["comparison"]["projector_distance"] for r in timed),
                               "max_analytic_eigenvalue_error": max((r["analytic_eigenvalue_error"] or 0.) for r in timed),
                               "method": timed[-1]["method"]}
                    for key in ("task_total_s", "solver_call_wall_s", "assembly_s", "solve_s", "transfer_s", "backend_validation_s", "initialization_s", "independent_validation_s"):
                        data = [r[key] for r in timed]
                        summary["median_" + key] = float(np.median(data))
                        summary["min_" + key] = min(data)
                        summary["max_" + key] = max(data)
                    summaries.append(summary)
    write_json(out / "results.json", {"schema_version": 1, "created_utc": datetime.now(timezone.utc).isoformat(),
                                      "backend_module_import_s": import_seconds,
                                      "records": records, "summary": summaries})
    _write_csv(out / "timings.csv", summaries)
    policy = recommend_policy(config, cases, records, summaries)
    write_json(out / "backend_recommendation.json", policy)
    checks = [{"case_id": r["case_id"], "backend": r["backend"], "phase": r["phase"], "repetition": r["repetition"],
               "check": check, "passed": passed}
              for r in records for check, passed in r.get("checks", {"backend_success": False}).items()]
    _write_csv(out / "checks.csv", checks)
    all_pass = all(r["validated"] for r in records)
    write_json(out / "validation_summary.json", {"all_pass": all_pass, "calls": len(records), "checks": len(checks),
                                                "failed_checks": [c for c in checks if not c["passed"]],
                                                "failed_calls": [{k: r.get(k) for k in ("case_id", "backend", "phase", "error")} for r in records if not r["validated"]]})
    (out / "RUNNING").unlink()
    (out / "COMPLETE").write_text(datetime.now(timezone.utc).isoformat() + "\n")
    manifest = {str(p.relative_to(out)): sha256(p) for p in out.rglob("*") if p.is_file() and p.name != "SHA256SUMS.json"}
    write_json(out / "SHA256SUMS.json", manifest)
    return all_pass


def _write_csv(path, rows):
    if not rows:
        Path(path).write_text("", encoding="utf-8")
        return
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with Path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def recommend_policy(config, cases, records, summary):
    """One validated global backend, chosen from aggregate measured task times.

    No per-case oracle and no free-chain analytic shortcut enters the timing.
    The recommendation is restricted to the measured N range and hardware.
    """
    dense = {r["case_id"]: r["median_task_total_s"] for r in summary if r["backend"] == "dense_cpu"}
    policy = {"schema_version": 1,
              "numerical_validation_complete": all(r["validated"] for r in records),
              "validated_mode_count": int(config["saved_eigenpairs"] + config["guard_eigenpairs"]),
              "coverage": {"n_min": min(c["N"] for c in cases), "n_max": max(c["N"] for c in cases),
                           "validated_count": int(config["saved_eigenpairs"] + config["guard_eigenpairs"])},
              "scope": "Frozen and analytic benchmark matrices on this workstation; no extrapolated GPU advantage.",
              "objective": "geometric mean of warm per-stability-task elapsed times; all cases equal weight",
              "timing_exclusions": "Input/output file access, interpreter startup, report rendering; first-use calls recorded separately.",
              "selection_rule": "All cases and repetitions must validate; select lowest aggregate time if >15% faster than dense reference, otherwise retain dense_cpu.",
              "minimum_measured_N": min(c["N"] for c in cases), "maximum_measured_N": max(c["N"] for c in cases),
              "candidates": [], "per_size": []}
    for backend in config["backends"]:
        rows = [r for r in summary if r["backend"] == backend]
        calls = [r for r in records if r["backend"] == backend]
        complete = len(rows) == len(cases) and all(r["timed_repetitions"] == config["timed_repetitions"] for r in rows)
        valid = complete and all(r["validated"] for r in calls)
        speedup = float(np.exp(np.mean([math.log(dense[r["case_id"]] / r["median_task_total_s"]) for r in rows]))) if rows else None
        policy["candidates"].append({"backend": backend, "eligible": valid, "completed_cases": len(rows),
                                      "geometric_mean_speedup_vs_dense": speedup,
                                      "slowest_relative_speedup": min((dense[r["case_id"]] / r["median_task_total_s"] for r in rows), default=None)})
        for n in sorted(set(c["N"] for c in cases)):
            selected = [r for r in rows if r["N"] == n]
            if selected:
                policy["per_size"].append({"backend": backend, "N": n, "cases": len(selected),
                                           "geometric_mean_speedup_vs_dense": float(np.exp(np.mean([math.log(dense[r["case_id"]] / r["median_task_total_s"]) for r in selected])))})
    eligible = [c for c in policy["candidates"] if c["eligible"]]
    winner = max(eligible, key=lambda c: c["geometric_mean_speedup_vs_dense"]) if eligible else None
    policy["recommended_backend"] = winner["backend"] if winner and winner["geometric_mean_speedup_vs_dense"] > 1.15 else "dense_cpu"
    policy["size_recommendations"] = []
    for n in sorted(set(c["N"] for c in cases)):
        size_cases = [c for c in cases if c["N"] == n]
        original_count = sum(c["kind"] == "frozen_stage02" for c in size_cases)
        repeated_count = sum(c["kind"] == "frozen_repeated_stage02" for c in size_cases)
        frozen_count = original_count + repeated_count
        adequate = len(size_cases) >= 3 and frozen_count >= 1
        choices = [p for p in policy["per_size"] if p["N"] == n and any(c["backend"] == p["backend"] and c["eligible"] for c in policy["candidates"])]
        best = max(choices, key=lambda p: p["geometric_mean_speedup_vs_dense"]) if choices else None
        choice = ((best["backend"] if best and best["geometric_mean_speedup_vs_dense"] > 1.15 else "dense_cpu")
                  if adequate else policy["recommended_backend"])
        policy["size_recommendations"].append({"N": n, "recommended_backend": choice,
                                               "numerical_validation_complete": policy["numerical_validation_complete"],
                                               "validated_count": policy["validated_mode_count"],
                                               "representative_frozen_cases": frozen_count,
                                               "representative_original_cases": original_count,
                                               "representative_repeated_cases": repeated_count,
                                               "source": "measured_size_group" if adequate else "global_validated_fallback"})
    policy["fallback_backend"] = "dense_cpu"
    policy["automatic_production_enablement"] = False
    policy["note"] = "The opt-in auto backend can read this validated policy. Existing Stage 2 defaults are not changed by this runner; N outside the measured range or larger mode counts use dense fallback."
    return policy


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--source-project", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="New directory; existing output is never overwritten")
    parser.add_argument("--backends", nargs="+", choices=["dense_cpu", "sparse_cpu", "gpu_all", "gpu_selected"])
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    passed = run_campaign(args.config.resolve(), args.source_project.resolve(), args.out.resolve(), args.backends)
    if args.report:
        from report_hessian_benchmark import build_report
        build_report(args.out.resolve())
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
