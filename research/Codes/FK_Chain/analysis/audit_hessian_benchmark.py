#!/usr/bin/env python3
"""Independently audit a completed Hessian benchmark without new simulations.

The audit checks archived bytes and recomputes numerical quantities directly
from frozen coordinates. Six frozen-state references are independently obtained
with dense NumPy eigvalsh; analytic controls use exact cyclic spectra. Optional
automatic-selection calls execute the archived solver snapshot and measured
policy, not a reimplementation of their selection rules. Audit output defaults
beside the completed run so its original manifest remains unchanged.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import sys
import time

for _name in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_name] = "1"

import numpy as np


def _json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def _sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def _classify(lowest, residual, n, scale):
    threshold = max(1e-9, 10*residual,
                    32*np.finfo(np.float64).eps*n*max(1., scale))
    label = ("unstable" if lowest < -threshold else
             "positive_curvature" if lowest > threshold else "soft_unresolved")
    return label, threshold


def _independent_diagnostics(u, g, values, vectors):
    """Assemble H*v from individual physical springs, not a backend matrix."""
    n = len(u)
    curvature = 4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
    applied = curvature[:, None]*vectors
    # Each column difference is the extension of the corresponding ring bond.
    difference = vectors-np.roll(vectors, -1, axis=0)
    applied += difference-np.roll(difference, 1, axis=0)
    residuals = np.linalg.norm(applied-vectors*values, axis=0)
    orthogonality = float(np.max(np.abs(vectors.T@vectors-np.eye(len(values)))))
    scale = float(np.max(np.abs(2+curvature)+2))
    residual = float(np.max(residuals))
    label, threshold = _classify(float(values[0]), residual, n, scale)
    return {"residual_max": residual, "scaled_residual": residual/max(1., scale),
            "orthogonality_error": orthogonality, "classification": label,
            "screening_threshold": threshold, "operator_scale": scale}


def _independent_reference(u, g, kind, family):
    n = len(u)
    if kind == "analytic_control":
        phase = .5 if family == "unstable_uniform" else 0.
        offset = 4*np.pi**2*g*np.cos(2*np.pi*phase)
        return np.sort(4*np.sin(np.pi*np.arange(n)/n)**2+offset)
    curvature = 4*np.pi**2*g*np.cos(2*np.pi*(u-np.rint(u)))
    matrix = np.diag(curvature)
    for a in range(n):
        b = (a+1) % n
        matrix[a, a] += 1.
        matrix[b, b] += 1.
        matrix[a, b] -= 1.
        matrix[b, a] -= 1.
    return np.linalg.eigvalsh(matrix)


def audit(run, output=None, *, check_auto=True):
    run = Path(run).resolve()
    output = Path(output).resolve() if output else run.parent/(run.name+"_independent_audit.json")
    if output == run or run in output.parents:
        raise ValueError("write the independent audit outside the completed run")
    checks, details, automatic = [], [], []

    def check(name, passed, detail=None):
        checks.append({"check": name, "passed": bool(passed), "detail": detail})

    check("completed_run_marker", (run/"COMPLETE").is_file() and not (run/"RUNNING").exists())
    if not checks[-1]["passed"]:
        raise ValueError("benchmark is not complete")
    started = time.perf_counter()
    manifest = _json(run/"SHA256SUMS.json")
    for relative, digest in manifest.items():
        path = (run/relative).resolve()
        safe = run in path.parents
        check("manifest:"+relative, safe and path.is_file() and _sha256(path) == digest)
    actual_files = {str(p.relative_to(run)) for p in run.rglob("*") if p.is_file()
                    and p.name != "SHA256SUMS.json" and "__pycache__" not in p.parts}
    check("manifest_complete_file_coverage", set(manifest) == actual_files,
          {"unlisted": sorted(actual_files-set(manifest)), "missing": sorted(set(manifest)-actual_files)})
    for name, digest in _json(run/"source_hashes.json").items():
        path = run/"source_snapshot"/name
        check("source_snapshot:"+name, path.is_file() and _sha256(path) == digest)

    config = _json(run/"config_resolved.json")
    cases = _json(run/"cases.json")
    results = _json(run/"results.json")
    records = results["records"]
    jsonl = [json.loads(line) for line in (run/"records.jsonl").read_text().splitlines() if line]
    check("raw_json_and_jsonl_identity", records == jsonl)
    check("unique_case_identifiers", len({c["id"] for c in cases}) == len(cases))
    thresholds = config["thresholds"]
    saved_k, guard_k = int(config["saved_eigenpairs"]), int(config["guard_eigenpairs"])
    backends = config["backends"]
    expected_calls = len(cases)*len(backends)*(config["warmup_repetitions"]+config["timed_repetitions"])+len(backends)
    check("raw_call_count", len(records) == expected_calls,
          {"expected": expected_calls, "actual": len(records)})
    expected_pairs = {(c["id"], b) for c in cases for b in backends}
    check("complete_case_backend_coverage", {(r["case_id"], r["backend"]) for r in records} == expected_pairs)
    phase_counts = Counter((r["case_id"], r["backend"], r["phase"]) for r in records)
    for case_id, backend in sorted(expected_pairs):
        for phase, repetitions in (("warmup", config["warmup_repetitions"]),
                                   ("timed", config["timed_repetitions"])):
            check(f"repetitions:{case_id}:{backend}:{phase}", phase_counts[(case_id, backend, phase)] == repetitions)
    for backend in backends:
        check("one_first_use_call:"+backend,
              sum(r["backend"] == backend and r["phase"] == "cold" for r in records) == 1)
    for index, record in enumerate(records):
        check(f"raw_call_success:{index}", record["status"] == "ok" and record["validated"] is True
              and bool(record.get("checks")) and all(record["checks"].values()))
    summaries = {(row["case_id"], row["backend"]): row for row in results["summary"]}
    check("summary_case_backend_coverage", set(summaries) == expected_pairs
          and len(results["summary"]) == len(expected_pairs))
    for pair, summary in summaries.items():
        timed = [r for r in records if (r["case_id"], r["backend"]) == pair and r["phase"] == "timed"]
        for field in summary:
            for prefix, operation in (("median_", np.median), ("min_", min), ("max_", max)):
                if field.startswith(prefix) and field[len(prefix):] in timed[0]:
                    values = [r[field[len(prefix):]] for r in timed]
                    actual = float(operation(values))
                    check(f"summary_timing:{pair[0]}:{pair[1]}:{field}",
                          abs(float(summary[field])-actual) <= 1e-14*max(1., abs(actual)))

    references, inputs, dense_arrays = {}, {}, {}
    for case in cases:
        label, n, j, g = case["id"], int(case["N"]), int(case["j"]), float(case["g"])
        input_path = run/case["input_path"]
        if case["kind"] == "analytic_control":
            with np.load(input_path, allow_pickle=False) as state:
                u = state["u"].copy()
                check("input_parameters:"+label, int(state["j"]) == j and float(state["g"]) == g)
            check("input_hash:"+label, _sha256(input_path) == case["input_sha256"])
            expected_u = np.full(n, .5 if case["family"] == "unstable_uniform" else 0.)
            check("analytic_input:"+label, np.array_equal(u, expected_u))
        else:
            u = np.atleast_1d(np.genfromtxt(input_path, delimiter=",", names=True)["u"])
            check("input_hash:"+label, _sha256(input_path) == case["source_sha256"])
            row = case["source_row"]
            check("frozen_input_parameters:"+label,
                  n == int(row["N"]) and j == int(row["j"]) and g == float(row["g"]))
        check("input_state:"+label, u.dtype == np.float64 and u.shape == (n,) and np.isfinite(u).all())
        inputs[label] = u
        reference = _independent_reference(u, g, case["kind"], case["family"])
        references[label] = reference
        for backend in backends:
            path = run/"eigenpairs"/f"{label}__{backend}.npz"
            with np.load(path, allow_pickle=False) as arrays:
                values, vectors = arrays["guarded_eigenvalues"].copy(), arrays["guarded_eigenvectors"].copy()
                k, count = min(n, saved_k), min(n, saved_k+guard_k)
                check(f"eigenpair_parameters:{label}:{backend}", np.array_equal(arrays["u"], u)
                      and int(arrays["j"]) == j and float(arrays["g"]) == g)
                check(f"fp64_shapes:{label}:{backend}", values.dtype == np.float64 and vectors.dtype == np.float64
                      and values.shape == (count,) and vectors.shape == (n, count))
                check(f"saved_subset:{label}:{backend}", np.array_equal(arrays["eigenvalues"], values[:k])
                      and np.array_equal(arrays["eigenvectors"], vectors[:, :k]))
            check(f"finite_signed_order:{label}:{backend}", np.isfinite(values).all()
                  and np.isfinite(vectors).all() and np.all(np.diff(values) >= 0))
            metrics = _independent_diagnostics(u, g, values, vectors)
            error = float(np.max(np.abs(values-reference[:len(values)])))
            check(f"independent_spectrum:{label}:{backend}", error <= thresholds["eigenvalue_absolute"], error)
            check(f"independent_residual:{label}:{backend}", metrics["scaled_residual"] <= thresholds["scaled_residual"], metrics["scaled_residual"])
            check(f"independent_orthogonality:{label}:{backend}", metrics["orthogonality_error"] <= thresholds["orthogonality"], metrics["orthogonality_error"])
            check(f"signed_classification:{label}:{backend}", metrics["classification"] == case["expected_classification"], metrics["classification"])
            details.append({"case_id": label, "backend": backend, "eigenvalue_error": error, **metrics})
            if backend == "dense_cpu":
                dense_arrays[label] = (values, vectors, metrics)

    # Check each retained repetition's eigenvalues against a separately derived
    # complete spectrum, rather than trusting the original pass/fail flags.
    for index, record in enumerate(records):
        values = np.asarray(record.get("eigenvalues", []), dtype=np.float64)
        reference = references[record["case_id"]]
        expected_count = min(len(reference), saved_k+guard_k)
        valid = values.shape == (expected_count,) and np.isfinite(values).all()
        error = float(np.max(np.abs(values-reference[:len(values)]))) if valid else None
        check(f"raw_call_independent_spectrum:{index}", valid and error <= thresholds["eigenvalue_absolute"], error)
        if valid:
            check(f"raw_call_signed_lowest:{index}", float(values[0]) == record["metrics"]["lambda_min"])

    policy_path = run/"backend_recommendation.json"
    policy = _json(policy_path)
    coverage = policy.get("coverage", {})
    check("policy_validation_completed", policy.get("numerical_validation_complete") is True)
    check("policy_measured_coverage", coverage.get("n_min") == min(c["N"] for c in cases)
          and coverage.get("n_max") == max(c["N"] for c in cases)
          and coverage.get("validated_count") == saved_k+guard_k)
    eligible = {c["backend"] for c in policy["candidates"] if c["eligible"]}
    check("policy_eligible_recommendation", policy["recommended_backend"] in eligible)
    speedups = {}
    for backend in backends:
        ratios = [summaries[(c["id"], "dense_cpu")]["median_task_total_s"] /
                  summaries[(c["id"], backend)]["median_task_total_s"] for c in cases]
        speedups[backend] = float(np.exp(np.mean(np.log(ratios))))
        candidate = next(c for c in policy["candidates"] if c["backend"] == backend)
        check("policy_speedup:"+backend,
              abs(candidate["geometric_mean_speedup_vs_dense"]-speedups[backend]) <= 1e-12)
    best = max(eligible, key=lambda backend: speedups[backend])
    expected_global = best if speedups[best] > 1.15 else "dense_cpu"
    check("policy_aggregate_selection", policy["recommended_backend"] == expected_global)
    for entry in policy.get("size_recommendations", []):
        check("policy_size_recommendation:"+str(entry["N"]),
              entry["N"] in {c["N"] for c in cases} and entry.get("numerical_validation_complete") is True
              and entry.get("validated_count") == saved_k+guard_k and entry["recommended_backend"] in eligible)
        size_cases = [c for c in cases if c["N"] == entry["N"]]
        frozen_count = sum(c["kind"] != "analytic_control" for c in size_cases)
        if len(size_cases) >= 3 and frozen_count >= 1:
            size_speedups = {backend: float(np.exp(np.mean(np.log([
                summaries[(c["id"], "dense_cpu")]["median_task_total_s"] /
                summaries[(c["id"], backend)]["median_task_total_s"] for c in size_cases]))))
                for backend in eligible}
            size_best = max(eligible, key=lambda backend: size_speedups[backend])
            expected = size_best if size_speedups[size_best] > 1.15 else "dense_cpu"
        else:
            expected = expected_global
        check("policy_measured_size_selection:"+str(entry["N"]), entry["recommended_backend"] == expected)

    if check_auto:
        snapshot = run/"source_snapshot"
        # Executing the snapshot must not add cache files to the archived run.
        sys.dont_write_bytecode = True
        sys.path.insert(0, str(snapshot))
        spec = importlib.util.spec_from_file_location("audited_fk_hessian_snapshot", snapshot/"hessian_backends.py")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        for case in cases:
            label = case["id"]
            try:
                result = module.solve(inputs[label], int(case["j"]), float(case["g"]),
                                      backend="auto", policy=policy_path, k=saved_k, guard=guard_k)
                values = result["eigenvalues"]
                dense_values, _, dense_metrics = dense_arrays[label]
                error = float(np.max(np.abs(values-dense_values[:len(values)])))
                independent = _independent_diagnostics(inputs[label], float(case["g"]),
                                                       result["validation_eigenvalues"], result["validation_eigenvectors"])
                local = [entry for entry in policy.get("size_recommendations", [])
                         if entry["N"] == case["N"]]
                expected_backend = local[0]["recommended_backend"] if local else policy["recommended_backend"]
                check("actual_auto:"+label, result["status"] == "ok"
                      and error <= thresholds["eigenvalue_absolute"]
                      and independent["scaled_residual"] <= thresholds["scaled_residual"]
                      and independent["orthogonality_error"] <= thresholds["orthogonality"]
                      and independent["classification"] == dense_metrics["classification"]
                      and result["metadata"]["policy_sha256"] == _sha256(policy_path)
                      and result["metadata"]["selected_backend"] == expected_backend
                      and result["metadata"]["fallback_reason"] is None)
                automatic.append({"case_id": label, "dense_eigenvalue_error": error,
                                  "expected_backend": expected_backend,
                                  "selected_backend": result["metadata"]["selected_backend"],
                                  "fallback_reason": result["metadata"]["fallback_reason"], **independent})
            except Exception as error:
                check("actual_auto:"+label, False, type(error).__name__+": "+str(error))
    answer = {"schema_version": 1, "created_utc": datetime.now(timezone.utc).isoformat(),
              "run": str(run), "auditor": str(Path(__file__).resolve()),
              "auditor_sha256": _sha256(__file__), "manifest_sha256": _sha256(run/"SHA256SUMS.json"),
              "all_pass": all(c["passed"] for c in checks), "check_count": len(checks),
              "case_count": len(cases), "backend_count": len(backends), "raw_call_count": len(records),
              "saved_eigensystem_count": len(details), "actual_auto_count": len(automatic),
              "auto_checked": check_auto, "elapsed_seconds": time.perf_counter()-started,
              "checks": checks, "failed_checks": [c for c in checks if not c["passed"]],
              "independent_eigenpairs": details, "actual_auto_results": automatic,
              "scope": "Archived bytes, exact controls, frozen-state dense references, physical-bond residuals, and archived auto solver; no relaxation/dynamics/transition inference."}
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(answer, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    print(json.dumps({"all_pass": answer["all_pass"], "checks": len(checks),
                      "failed_checks": answer["failed_checks"], "output": str(output)}, indent=2))
    return answer


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--out", type=Path, help="JSON audit outside the completed run")
    parser.add_argument("--skip-auto", action="store_true", help="Audit archive without executing its automatic selector")
    args = parser.parse_args()
    return 0 if audit(args.run, args.out, check_auto=not args.skip_auto)["all_pass"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
