"""Validated double-precision Hessian backends for the periodic FK chain.

``dense_cpu`` is the unchanged numerical algorithm used by Stage 2: construct
the complete dense matrix and call ``numpy.linalg.eigh``. ``sparse_cpu`` exploits
the cycle graph more strongly than a general sparse iterative eigensolver. Its
vertex order 0, 1, N-1, 2, N-2, ... reduces the exact cyclic Hessian to symmetric
bandwidth two; SciPy/LAPACK then computes the requested lowest algebraic
eigenpairs. The input matrix storage is O(N), but LAPACK's eigenvector reduction
can additionally allocate an O(N**2) orthogonal transform Q: this is not a claim
of O(N) total solver workspace. No shift, absolute value, or frequency clipping
is applied. Selected-index LAPACK retains degeneracies that a single-vector
Krylov iteration can miss.

All backends are checked using an independently expressed O(N*k) cyclic operator.
The classification uses the Stage 2 engineering threshold; it is neither a
rigorous eigenvalue error bound nor evidence of a global minimum. In particular,
the ``soft_unresolved`` classification does not assert a zero or gapless mode.

Optional GPU implementations live in hessian_gpu.py and load only when selected.
GPU failure never silently falls back to CPU. This module leaves the Stage 2
default backend and historical results unchanged.
"""
from __future__ import annotations

from importlib import import_module
import hashlib
import json
from pathlib import Path
import time

import numpy as np


_EXPLICIT_BACKENDS = ("dense_cpu", "sparse_cpu", "gpu_selected", "gpu_all")


def load_policy(policy):
    """Return a JSON policy and content hash, without executing external code.

    A path is hashed byte for byte; a dict is hashed as canonical sorted JSON.
    Invalid input raises ValueError/OSError, which the conservative auto selector
    catches and records before selecting dense_cpu.
    """
    if policy is None:
        return None, None
    if isinstance(policy, dict):
        try:
            raw = json.dumps(policy, sort_keys=True, separators=(",", ":"),
                             allow_nan=False).encode("utf-8")
        except (TypeError, ValueError) as error:
            raise ValueError("selection policy must contain finite JSON data") from error
    else:
        try:
            raw = Path(policy).read_bytes()
        except TypeError as error:
            raise ValueError("policy must be a JSON path, dict, or None") from error
    parsed = json.loads(raw)
    if not isinstance(parsed, dict):
        raise ValueError("selection policy must be a JSON object")
    return parsed, hashlib.sha256(raw).hexdigest()


def select_backend(n, k=8, *, guard=4, policy=None):
    """Select a measured backend conservatively, with explicit provenance.

    Policies require completed numerical validation, inclusive measured N
    coverage, and enough validated eigenpairs for the saved count plus guards.
    Local decisions come from ``size_recommendations`` rather than raw timing
    rows named ``per_size``. The closest validated size is measured in log N.
    Unavailable dependencies or runtime failures are handled by solve(auto),
    which records the failed selection and executes dense_cpu.
    """
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 2:
        raise ValueError("n must be an integer >= 2")
    if isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer)) or k < 1:
        raise ValueError("k must be a positive integer")
    if isinstance(guard, (bool, np.bool_)) or not isinstance(guard, (int, np.integer)) or guard < 0:
        raise ValueError("guard must be a nonnegative integer")
    selection = {"requested_backend": "auto", "selected_backend": "dense_cpu",
                 "policy_sha256": None, "fallback_reason": None,
                 "policy_recommendation_N": None}
    try:
        parsed, digest = load_policy(policy)
    except (OSError, ValueError, TypeError) as error:
        selection["fallback_reason"] = "invalid_or_unreadable_policy: " + str(error)
        return selection
    selection["policy_sha256"] = digest
    if parsed is None:
        selection["fallback_reason"] = "no_selection_policy"
        return selection
    if type(parsed.get("schema_version")) is not int or parsed["schema_version"] != 1:
        selection["fallback_reason"] = "unsupported_policy_schema"
        return selection
    if parsed.get("numerical_validation_complete") is not True:
        selection["fallback_reason"] = "policy_numerical_validation_incomplete"
        return selection
    coverage = parsed.get("coverage", {})
    if not isinstance(coverage, dict):
        selection["fallback_reason"] = "invalid_policy_coverage"
        return selection
    minimum, maximum = coverage.get("n_min"), coverage.get("n_max")
    validated_count = coverage.get("validated_count")
    positive_integer = lambda value: (not isinstance(value, (bool, np.bool_))
                                      and isinstance(value, (int, np.integer)) and value > 0)
    if not all(positive_integer(value) for value in (minimum, maximum, validated_count)) or minimum > maximum:
        selection["fallback_reason"] = "invalid_policy_coverage"
        return selection
    if not minimum <= n <= maximum:
        selection["fallback_reason"] = "N_outside_measured_coverage"
        return selection
    needed = min(n, min(int(k), n) + int(guard))
    if needed > validated_count:
        selection["fallback_reason"] = "requested_eigenpairs_exceed_validated_count"
        return selection
    entries = parsed.get("size_recommendations", [])
    if not isinstance(entries, list):
        selection["fallback_reason"] = "invalid_size_recommendations"
        return selection
    valid_entries = [entry for entry in entries
                     if isinstance(entry, dict)
                     and positive_integer(entry.get("N"))
                     and minimum <= entry["N"] <= maximum
                     and entry.get("numerical_validation_complete") is True
                     and positive_integer(entry.get("validated_count"))
                     and entry["validated_count"] >= needed
                     and entry.get("recommended_backend") in _EXPLICIT_BACKENDS]
    if valid_entries:
        chosen = min(valid_entries, key=lambda entry: (abs(np.log(float(entry["N"]) / n)), entry["N"]))
        recommendation = chosen["recommended_backend"]
        selection["policy_recommendation_N"] = int(chosen["N"])
        selection["policy_recommendation_source"] = chosen.get("source", "validated_size_recommendation")
    else:
        recommendation = parsed.get("recommended_backend")
        selection["policy_recommendation_source"] = "global_validated_recommendation"
    if recommendation not in _EXPLICIT_BACKENDS:
        selection["fallback_reason"] = "invalid_recommended_backend"
        return selection
    selection["selected_backend"] = recommendation
    return selection


def _state(u, j, g):
    u = np.asarray(u, dtype=np.float64)
    if u.ndim != 1 or len(u) < 2 or not np.all(np.isfinite(u)):
        raise ValueError("u must be a finite one-dimensional array with N >= 2")
    if isinstance(j, (bool, np.bool_)) or not isinstance(j, (int, np.integer)):
        raise ValueError("j must be an integer winding number")
    j = int(j)
    if len(u) + j <= 0:
        raise ValueError("the number M=N+j of substrate periods must be positive")
    if not np.isscalar(g) or not np.isfinite(g) or g < 0:
        raise ValueError("g must be finite and nonnegative")
    return u, j, float(g)


def _curvature(u, g):
    # Same represented-integer reduction as the C and Stage 2 implementations.
    return 4.0 * np.pi**2 * g * np.cos(2.0 * np.pi * (u - np.rint(u)))


def dense_hessian(u, j, g):
    """Reconstruct every physical spring, accumulating both bonds when N=2."""
    u, _, g = _state(u, j, g)
    n = len(u)
    matrix = np.zeros((n, n), dtype=np.float64)
    sites = np.arange(n)
    neighbors = (sites + 1) % n
    np.add.at(matrix, (sites, sites), 1.0)
    np.add.at(matrix, (neighbors, neighbors), 1.0)
    np.add.at(matrix, (sites, neighbors), -1.0)
    np.add.at(matrix, (neighbors, sites), -1.0)
    matrix[sites, sites] += _curvature(u, g)
    return matrix


def cycle_order(n):
    """Return the cycle-vertex permutation with maximum edge span two."""
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)) or n < 2:
        raise ValueError("n must be an integer >= 2")
    order = np.empty(n, dtype=np.int64)
    order[0] = 0
    low, high, position = 1, n - 1, 1
    while low <= high:
        order[position] = low
        low += 1
        position += 1
        if low <= high:
            order[position] = high
            high -= 1
            position += 1
    return order


def banded_hessian(u, j, g):
    """Return (lower-band storage, order) for H[order,order].

    SciPy lower-band storage is ``ab[row-column, column]``. Each original ring
    spring is accumulated explicitly. In particular, N=2 has two springs and
    therefore lower off-diagonal -2. No dense matrix is allocated here.
    """
    u, _, g = _state(u, j, g)
    n = len(u)
    order = cycle_order(n)
    inverse = np.empty(n, dtype=np.int64)
    inverse[order] = np.arange(n)
    matrix = np.zeros((min(3, n), n), dtype=np.float64, order="F")
    matrix[0] = 2.0 + _curvature(u, g)[order]
    sites = np.arange(n)
    first = inverse[sites]
    second = inverse[(sites + 1) % n]
    columns = np.minimum(first, second)
    spans = np.abs(first - second)
    if np.max(spans) > 2:
        raise RuntimeError("cycle permutation did not achieve bandwidth two")
    np.add.at(matrix, (spans, columns), -1.0)
    return matrix, order


def apply_hessian(u, j, g, vectors):
    """Apply the exact cyclic Hessian without assembly; accepts N or N-by-k."""
    u, _, g = _state(u, j, g)
    vectors = np.asarray(vectors, dtype=np.float64)
    if vectors.ndim not in (1, 2) or vectors.shape[0] != len(u):
        raise ValueError("vectors must have shape (N,) or (N,k)")
    if not np.all(np.isfinite(vectors)):
        raise ValueError("vectors must be finite")
    diagonal = 2.0 + _curvature(u, g)
    if vectors.ndim == 2:
        diagonal = diagonal[:, None]
    return (diagonal * vectors - np.roll(vectors, 1, axis=0)
            - np.roll(vectors, -1, axis=0))


def _maximum_force(u, j, g):
    strain = np.roll(u, -1) - u
    strain[-1] = (u[0] + j) - u[-1]
    force = (strain - np.roll(strain, 1)
             - 2.0 * np.pi * g * np.sin(2.0 * np.pi * (u - np.rint(u))))
    return float(np.max(np.abs(force)))


def solve(u, j, g, backend="dense_cpu", k=8, *, tol=1e-12,
          maxiter=None, force_tolerance=1e-10, guard=4, policy=None):
    """Return the signed lowest Hessian eigenpairs with independent checks.

    ``k`` must be a positive integer and is clipped to N. Four additional
    eigenpairs are computed by default, allowing a benchmark to compare complete
    degenerate clusters even when the saved k cuts a pair. They are returned as
    ``validation_eigenvalues`` and ``validation_eigenvectors``. ``tol`` and
    ``maxiter`` are validated for API compatibility; the direct LAPACK CPU
    methods do not use an iterative tolerance or iteration cap.

    Backends: dense_cpu, sparse_cpu, gpu_selected, gpu_all; gpu aliases
    gpu_selected. ``auto`` requires a validated benchmark policy and otherwise
    records a conservative dense_cpu fallback. Explicit backends never silently
    fall back. Timings include independent validation in total_s. Dense and
    selected banded CPU calls both include their array assembly in assembly_s.
    GPU-specific timings are supplied by the optional backend, with full
    end-to-end time independently measured here.
    """
    started = time.perf_counter()
    u, j, g = _state(u, j, g)
    n = len(u)
    if isinstance(k, (bool, np.bool_)) or not isinstance(k, (int, np.integer)) or k < 1:
        raise ValueError("k must be a positive integer")
    if isinstance(guard, (bool, np.bool_)) or not isinstance(guard, (int, np.integer)) or guard < 0:
        raise ValueError("guard must be a nonnegative integer")
    if not np.isfinite(tol) or tol <= 0:
        raise ValueError("tol must be finite and positive")
    if not np.isfinite(force_tolerance) or force_tolerance <= 0:
        raise ValueError("force_tolerance must be finite and positive")
    if maxiter is not None and (isinstance(maxiter, (bool, np.bool_))
                               or not isinstance(maxiter, (int, np.integer)) or maxiter < 1):
        raise ValueError("maxiter must be None or a positive integer")
    requested_backend = backend
    aliases = {"gpu": "gpu_selected"}
    backend = aliases.get(backend, backend)
    if backend == "auto":
        selection_started = time.perf_counter()
        selection = select_backend(n, k, guard=guard, policy=policy)
        selection_time = time.perf_counter() - selection_started
        selected = selection["selected_backend"]
        selection["policy_selected_backend"] = selected
        failed_trial = None
        failed_trial_started = time.perf_counter()
        try:
            result = solve(u, j, g, backend=selected, k=k, tol=tol,
                           maxiter=maxiter, force_tolerance=force_tolerance, guard=guard)
        except (ImportError, OSError, RuntimeError, AttributeError, np.linalg.LinAlgError) as error:
            if selected == "dense_cpu":
                raise
            failed_trial = {"backend": selected, "error": type(error).__name__ + ": " + str(error),
                            "elapsed_s": time.perf_counter() - failed_trial_started}
            result = None
            selection["fallback_reason"] = "selected_backend_unavailable_or_failed: " + failed_trial["error"]
        if result is not None and result["status"] != "ok" and selected != "dense_cpu":
            failed_trial = {"backend": selected, "status": result["status"],
                            "validation": result["validation"],
                            "elapsed_s": time.perf_counter() - failed_trial_started}
            selection["fallback_reason"] = "selected_backend_failed_independent_validation"
            result = None
        if result is None:
            selected = "dense_cpu"
            result = solve(u, j, g, backend=selected, k=k, tol=tol,
                           maxiter=maxiter, force_tolerance=force_tolerance, guard=guard)
        selection["selected_backend"] = selected
        selection["auto_selection_s"] = selection_time
        if failed_trial is not None:
            selection["failed_backend_attempt"] = failed_trial
            result["timings_seconds"]["fallback_s"] = failed_trial["elapsed_s"]
        result["metadata"].update(selection)
        result["timings_seconds"]["setup_s"] += selection_time
        result["timings_seconds"]["total_s"] = time.perf_counter() - started
        return result
    if backend not in _EXPLICIT_BACKENDS:
        raise ValueError("unknown Hessian backend: " + str(backend))
    saved = min(int(k), n)
    count = min(n, saved + int(guard))
    timings = {name: 0.0 for name in
               ("setup_s", "assembly_s", "solve_s", "transfer_s", "validation_s", "total_s")}
    timings["setup_s"] = time.perf_counter() - started
    metadata = {"backend": backend, "requested_backend": requested_backend,
                "selected_backend": backend, "policy_sha256": None,
                "fallback_reason": None, "dtype": "float64", "n": n, "j": j,
                "g": g, "requested_k": int(k), "saved_k": saved,
                "guard_k": count - saved, "lowest_algebraic": True,
                "iterative_tolerance_used": False, "tol_requested": float(tol),
                "maxiter_requested": maxiter}
    if backend == "dense_cpu":
        tick = time.perf_counter()
        matrix = dense_hessian(u, j, g)
        timings["assembly_s"] = time.perf_counter() - tick
        tick = time.perf_counter()
        all_values, all_vectors = np.linalg.eigh(matrix)
        timings["solve_s"] = time.perf_counter() - tick
        values, vectors = all_values[:count].copy(), all_vectors[:, :count].copy()
        computed = n
        method = "numpy.linalg.eigh_dense_full_lowest_algebraic"
        metadata.update({"matrix_storage_bytes": int(matrix.nbytes),
                         "lowest_selection_basis": "complete dense symmetric spectrum"})
    elif backend == "sparse_cpu":
        tick = time.perf_counter()
        scipy_linalg = import_module("scipy.linalg")
        timings["setup_s"] += time.perf_counter() - tick
        tick = time.perf_counter()
        matrix, order = banded_hessian(u, j, g)
        timings["assembly_s"] = time.perf_counter() - tick
        tick = time.perf_counter()
        values, ordered_vectors = scipy_linalg.eig_banded(
            matrix, lower=True, eigvals_only=False, overwrite_a_band=True,
            select="i", select_range=(0, count - 1), check_finite=False)
        timings["solve_s"] = time.perf_counter() - tick
        vectors = np.empty_like(ordered_vectors)
        vectors[order, :] = ordered_vectors
        computed = count
        method = "scipy.linalg.eig_banded_cycle_bandwidth2_selected_lowest_algebraic"
        metadata.update({"matrix_storage_bytes": int(matrix.nbytes),
                         "half_bandwidth": min(2, n - 1),
                         "permutation": "0,1,N-1,2,N-2,...",
                         "lowest_selection_basis": "selected-index symmetric banded LAPACK",
                         "workspace_note": "O(N) input band; LAPACK eigenvector reduction may allocate O(N**2) Q",
                         "dense_reduction_transform_bytes_estimate": int(8 * n * n),
                         "sparse_algorithm_note": "structure-exploiting direct banded solver; no ARPACK"})
    else:
        tick = time.perf_counter()
        gpu_module = (import_module(".hessian_gpu", package=__package__)
                      if __package__ else import_module("hessian_gpu"))
        timings["setup_s"] += time.perf_counter() - tick
        gpu_result = gpu_module.solve_gpu(u, j, g, k=count,
                                         mode="all" if backend == "gpu_all" else "selected")
        if gpu_result.get("status", "ok") != "ok":
            raise RuntimeError("GPU solver failed: " + str(gpu_result.get("status")))
        values = np.asarray(gpu_result["eigenvalues"], dtype=np.float64)
        vectors = np.asarray(gpu_result["eigenvectors"], dtype=np.float64)
        method = gpu_result["method"]
        computed = int(gpu_result.get("computed_eigenpairs", n if backend == "gpu_all" else count))
        for key, value in gpu_result.get("timings_seconds", {}).items():
            if key in timings and key != "total_s":
                timings[key] += float(value)
        metadata["gpu"] = gpu_result.get("metadata", {})
        metadata["lowest_selection_basis"] = "cuSOLVER symmetric selected-index" if backend == "gpu_selected" else "cuSOLVER complete symmetric spectrum"
        if values.ndim != 1 or len(values) < count or vectors.shape != (n, len(values)):
            raise RuntimeError("GPU solver returned an incomplete or malformed eigensystem")
        values, vectors = values[:count].copy(), vectors[:, :count].copy()
    validation_started = time.perf_counter()
    if values.shape != (count,) or vectors.shape != (n, count):
        raise RuntimeError("backend returned a malformed eigensystem")
    if not np.all(np.isfinite(values)) or not np.all(np.isfinite(vectors)):
        raise RuntimeError("backend returned nonfinite eigenpairs")
    if np.any(np.diff(values) < 0):
        raise RuntimeError("backend returned eigenvalues outside algebraic order")
    for column in range(count):
        pivot = np.argmax(np.abs(vectors[:, column]))
        if vectors[pivot, column] < 0:
            vectors[:, column] *= -1.0
    residuals = np.linalg.norm(apply_hessian(u, j, g, vectors) - vectors * values, axis=0)
    residual_max = float(np.max(residuals))
    orthogonality = float(np.max(np.abs(vectors.T @ vectors - np.eye(count))))
    operator_scale = float(np.max(np.abs(2.0 + _curvature(u, g))) + 2.0)
    epsilon = np.finfo(np.float64).eps
    roundoff = float(32.0 * epsilon * n * max(1.0, operator_scale))
    threshold = float(max(1e-9, 10.0 * residual_max, roundoff))
    lowest = float(values[0])
    classification = ("unstable" if lowest < -threshold else
                      "positive_curvature" if lowest > threshold else "soft_unresolved")
    residual_acceptance = float(max(1e-11 * max(1.0, operator_scale),
                                    256.0 * epsilon * n * max(1.0, operator_scale)))
    orthogonality_acceptance = float(max(1e-10, 256.0 * epsilon * n))
    passed = bool(residual_max <= residual_acceptance and orthogonality <= orthogonality_acceptance)
    cluster_tolerance = float(max(10.0 * residual_max, 128.0 * epsilon * max(1.0, operator_scale)))
    metadata["boundary_cluster_truncated"] = bool(saved < count and abs(values[saved] - values[saved - 1]) <= cluster_tolerance)
    metadata["cluster_tolerance"] = cluster_tolerance
    max_force = _maximum_force(u, j, g)
    timings["validation_s"] += time.perf_counter() - validation_started
    timings["total_s"] = time.perf_counter() - started
    return {
        "eigenvalues": values[:saved].copy(), "eigenvectors": vectors[:, :saved].copy(),
        "validation_eigenvalues": values.copy(), "validation_eigenvectors": vectors.copy(),
        "lambda_min": lowest, "residuals": residuals[:saved].copy(),
        "residual_max": residual_max, "orthogonality_error": orthogonality,
        "operator_scale": operator_scale, "roundoff_scale": roundoff,
        "screening_threshold": threshold, "classification": classification,
        "force_converged": bool(max_force <= force_tolerance),
        "force_tolerance": float(force_tolerance), "max_force": max_force,
        "computed_eigenpairs": computed, "saved_eigenpairs": saved,
        "method": method, "status": "ok" if passed else "validation_failed",
        "timings_seconds": timings, "metadata": metadata,
        "validation": {"passed": passed, "residual_method": "independent cyclic matrix-free application",
                       "residual_max": residual_max, "residual_acceptance": residual_acceptance,
                       "orthogonality_error": orthogonality,
                       "orthogonality_acceptance": orthogonality_acceptance,
                       "signed_lowest_selection": metadata["lowest_selection_basis"]},
        "screening_note": "coarse numerical screen; not a rigorous error bound or global-minimum proof",
    }
