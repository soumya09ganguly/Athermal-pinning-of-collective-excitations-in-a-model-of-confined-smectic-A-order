"""Independent signed FP64 Hessian backend checks; no dynamics are run.

Run CPU checks with ``python -m unittest discover -s tests -p
test_hessian_backends.py -v``. Set ``FK_TEST_GPU=1`` to require and check both
CUDA backends; requested GPU failures are test failures, never silent skips.
The exact cyclic spectra and Fourier invariant spaces are independent of the
backend's assembly. Frozen site/bond kink CSV files originate in Stage 01.
"""
from __future__ import annotations

import csv
import copy
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest.mock import patch

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
import hessian_backends
from hessian_backends import apply_hessian, banded_hessian, dense_hessian, load_policy, select_backend, solve


def independent_matrix(u, g):
    """Physical-bond sum; N=2 has two springs joining the same two sites."""
    u = np.asarray(u, dtype=np.float64)
    n = len(u)
    matrix = np.diag(4.0 * np.pi**2 * g * np.cos(2.0 * np.pi * (u - np.rint(u))))
    for a in range(n):
        b = (a + 1) % n
        edge = np.zeros(n)
        edge[a], edge[b] = 1.0, -1.0
        matrix += np.outer(edge, edge)
    return matrix


def exact_uniform_spectrum(n, g, phase=0.0):
    offset = 4.0 * np.pi**2 * g * np.cos(2.0 * np.pi * phase)
    return np.sort(4.0 * np.sin(np.pi * np.arange(n) / n)**2 + offset)


def load_frozen(label):
    path = ROOT / "tests" / "fixtures" / f"hessian_{label}_g1e2.csv"
    with path.open(newline="") as handle:
        return np.array([float(row["u"]) for row in csv.DictReader(handle)])


def backend_list():
    names = ["dense_cpu", "sparse_cpu"]
    if os.environ.get("FK_TEST_GPU") == "1":
        names += ["gpu_selected", "gpu_all"]
    return names


class HessianAssemblyTests(unittest.TestCase):
    def test_explicit_bonds_matrixfree_and_cyclic_banded_permutation(self):
        rng = np.random.default_rng(207041)
        for n in (2, 3, 4, 5, 16, 31, 64, 65):
            with self.subTest(n=n):
                u = .173 + np.arange(n) / n + rng.normal(0, .19, n)
                expected = independent_matrix(u, .013)
                np.testing.assert_allclose(dense_hessian(u, 1, .013), expected,
                                           rtol=0, atol=8e-16)
                vectors = rng.normal(size=(n, 4))
                np.testing.assert_allclose(apply_hessian(u, 1, .013, vectors),
                                           expected @ vectors, rtol=3e-15, atol=3e-15)
                banded, order = banded_hessian(u, 1, .013)
                order = np.asarray(order)
                np.testing.assert_array_equal(np.sort(order), np.arange(n))
                self.assertLessEqual(banded.shape[0], 3,
                                     "cycle permutation must have bandwidth at most two")
                reconstructed = np.zeros((n, n))
                for j in range(n):
                    for diagonal in range(banded.shape[0]):
                        i = j + diagonal
                        if i < n:
                            reconstructed[i, j] = banded[diagonal, j]
                            reconstructed[j, i] = banded[diagonal, j]
                np.testing.assert_allclose(reconstructed,
                                           expected[np.ix_(order, order)],
                                           rtol=0, atol=8e-16)

    def test_two_site_ring_has_two_springs(self):
        np.testing.assert_array_equal(dense_hessian(np.zeros(2), 0, 0),
                                      np.array([[2., -2.], [-2., 2.]]))
        for backend in backend_list():
            with self.subTest(backend=backend):
                result = solve(np.zeros(2), 0, 0, backend=backend)
                np.testing.assert_allclose(result["eigenvalues"], [0., 4.],
                                           rtol=0, atol=5e-14)


class SignedSpectrumTests(unittest.TestCase):
    def assert_valid_eigenpairs(self, u, g, result, k):
        matrix = independent_matrix(u, g)
        values = np.asarray(result["eigenvalues"])
        vectors = np.asarray(result["eigenvectors"])
        self.assertEqual(values.dtype, np.dtype(np.float64))
        self.assertEqual(vectors.dtype, np.dtype(np.float64))
        self.assertEqual(values.shape, (k,))
        self.assertEqual(vectors.shape, (len(u), k))
        self.assertTrue(np.all(np.diff(values) >= -1e-14))
        residuals = np.linalg.norm(matrix @ vectors - vectors * values, axis=0)
        self.assertLess(float(np.max(residuals)), 2e-10)
        self.assertLess(float(np.max(np.abs(vectors.T @ vectors - np.eye(k)))), 2e-10)
        guarded_vectors = np.asarray(result["validation_eigenvectors"])
        guarded_values = np.asarray(result["validation_eigenvalues"])
        guarded_residuals = np.linalg.norm(
            matrix @ guarded_vectors - guarded_vectors * guarded_values, axis=0)
        np.testing.assert_allclose(result["residual_max"], np.max(guarded_residuals),
                                   rtol=0, atol=3e-14)
        self.assertAlmostEqual(result["lambda_min"], values[0], places=14)
        self.assertEqual(result["status"], "ok")
        self.assertTrue(result["validation"]["passed"])

    def test_exact_uniform_full_and_selected_signed_spectra(self):
        for backend in backend_list():
            for n in (2, 3, 16, 65):
                for g, phase in ((0., 0.), (.001, 0.), (.2, .5)):
                    for k in sorted({min(8, n), n}):
                        with self.subTest(backend=backend, n=n, g=g, phase=phase, k=k):
                            u = np.full(n, phase)
                            result = solve(u, 0, g, backend=backend, k=k)
                            np.testing.assert_allclose(result["eigenvalues"],
                                                       exact_uniform_spectrum(n, g, phase)[:k],
                                                       rtol=0, atol=3e-12)
                            self.assert_valid_eigenpairs(u, g, result, k)
                            if phase == .5:
                                self.assertEqual(result["classification"], "unstable")
                                self.assertLess(result["lambda_min"], -7.,
                                                "return lowest algebraic, not smallest magnitude")
                            elif g == 0:
                                self.assertEqual(result["classification"], "soft_unresolved")
                            else:
                                self.assertEqual(result["classification"], "positive_curvature")

    def test_near_zero_values_are_preserved_with_both_signs(self):
        n, g = 32, 1e-12
        for backend in backend_list():
            for phase, sign in ((0., 1.), (.5, -1.)):
                with self.subTest(backend=backend, phase=phase):
                    result = solve(np.full(n, phase), 0, g, backend=backend, k=5)
                    self.assertEqual(result["classification"], "soft_unresolved")
                    self.assertGreater(sign * result["lambda_min"], 0.,
                                       "do not abs-transform or clip soft eigenvalues")
                    self.assertAlmostEqual(result["lambda_min"], sign * 4*np.pi**2*g,
                                           delta=2e-14)

    def test_complete_degenerate_clusters_compare_fourier_subspaces(self):
        n, k, g = 64, 7, .001
        x = np.arange(n)
        columns = [np.ones(n) / np.sqrt(n)]
        for wave_number in (1, 2, 3):
            columns += [np.sqrt(2/n)*np.cos(2*np.pi*wave_number*x/n),
                        np.sqrt(2/n)*np.sin(2*np.pi*wave_number*x/n)]
        fourier = np.column_stack(columns)
        for backend in backend_list():
            with self.subTest(backend=backend):
                result = solve(np.zeros(n), 0, g, backend=backend, k=k)
                vectors = result["eigenvectors"]
                self.assertFalse(result["metadata"]["boundary_cluster_truncated"])
                for lo, hi in ((0, 1), (1, 3), (3, 5), (5, 7)):
                    # Individual vectors in each doublet can rotate arbitrarily.
                    actual = vectors[:, lo:hi] @ vectors[:, lo:hi].T
                    expected = fourier[:, lo:hi] @ fourier[:, lo:hi].T
                    np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-11)
                cut_pair = solve(np.zeros(n), 0, g, backend=backend, k=8)
                self.assertTrue(cut_pair["metadata"]["boundary_cluster_truncated"])
                self.assertGreater(len(cut_pair["validation_eigenvalues"]), 8)

    def test_nonuniform_frozen_inputs_match_independent_dense_reference(self):
        rng = np.random.default_rng(21609)
        cases = [(rng.uniform(-.8, 1.9, 97), 2, .013, None),
                 (load_frozen("site"), 1, .01, -.000323886078524),
                 (load_frozen("bond"), 1, .01, .000324082626819)]
        for backend in backend_list():
            for case_id, (u, j, g, known_minimum) in enumerate(cases):
                with self.subTest(backend=backend, case=case_id):
                    reference = np.linalg.eigvalsh(independent_matrix(u, g))[:8]
                    result = solve(u, j, g, backend=backend, k=8)
                    np.testing.assert_allclose(result["eigenvalues"], reference,
                                               rtol=0, atol=3e-12)
                    self.assert_valid_eigenpairs(u, g, result, 8)
                    if known_minimum is not None:
                        self.assertAlmostEqual(result["lambda_min"], known_minimum,
                                               delta=3e-13)
                        self.assertTrue(result["force_converged"])
                        expected_class = "unstable" if known_minimum < 0 else "positive_curvature"
                        self.assertEqual(result["classification"], expected_class)

    def test_curvature_does_not_replace_stationarity(self):
        for backend in backend_list():
            with self.subTest(backend=backend):
                result = solve(np.full(17, .1), 0, .001, backend=backend)
                self.assertEqual(result["classification"], "positive_curvature")
                self.assertFalse(result["force_converged"])

    def test_invalid_inputs_are_rejected_before_backend_execution(self):
        bad_states = [([0.], 0, .001), ([[0., 0.]], 0, .001),
                      ([0., np.nan], 0, .001), ([0., np.inf], 0, .001),
                      ([0., 0.], -2, .001), ([0., 0.], .5, .001),
                      ([0., 0.], True, .001), ([0., 0.], 0, -.001),
                      ([0., 0.], 0, np.nan)]
        for backend in backend_list():
            for u, j, g in bad_states:
                with self.subTest(backend=backend, u=u, j=j, g=g):
                    with self.assertRaises(ValueError):
                        solve(u, j, g, backend=backend)
            for options in ({"k": 0}, {"k": -1}, {"k": True}, {"k": 1.5},
                            {"tol": 0}, {"tol": np.inf}, {"force_tolerance": 0}):
                with self.subTest(backend=backend, options=options):
                    with self.assertRaises(ValueError):
                        solve(np.zeros(8), 0, .001, backend=backend, **options)
        with self.assertRaises(ValueError):
            solve(np.zeros(8), 0, .001, backend="unrecognized_backend")


def validated_policy(backend="sparse_cpu"):
    """Small explicitly bounded stand-in for a completed measured policy."""
    return {"schema_version": 1, "numerical_validation_complete": True,
            "coverage": {"n_min": 16, "n_max": 128, "validated_count": 12},
            "recommended_backend": backend,
            "size_recommendations": [
                {"N": 32, "recommended_backend": backend,
                 "numerical_validation_complete": True, "validated_count": 12},
                {"N": 64, "recommended_backend": backend,
                 "numerical_validation_complete": True, "validated_count": 12}]}


class AutomaticPolicyTests(unittest.TestCase):
    def test_no_unvalidated_or_unreadable_policy_uses_dense(self):
        unvalidated = validated_policy()
        unvalidated["numerical_validation_complete"] = False
        with tempfile.TemporaryDirectory() as temporary:
            broken = Path(temporary) / "malformed.json"
            broken.write_text("not JSON", encoding="utf-8")
            policies = (None, unvalidated, broken, Path(temporary) / "missing.json")
            for policy in policies:
                with self.subTest(policy=str(policy)):
                    selected = select_backend(32, policy=policy)
                    self.assertEqual(selected["selected_backend"], "dense_cpu")
                    self.assertIsNotNone(selected["fallback_reason"])
                    result = solve(np.zeros(32), 0, .001, backend="auto", policy=policy)
                    self.assertEqual(result["metadata"]["selected_backend"], "dense_cpu")
                    self.assertIsNotNone(result["metadata"]["fallback_reason"])

    def test_outside_measured_size_or_mode_count_uses_dense(self):
        policy = validated_policy()
        for n, k, guard in ((8, 8, 4), (256, 8, 4), (64, 13, 0), (64, 9, 4)):
            with self.subTest(n=n, k=k, guard=guard):
                selected = select_backend(n, k=k, guard=guard, policy=policy)
                self.assertEqual(selected["selected_backend"], "dense_cpu")
                self.assertIsNotNone(selected["fallback_reason"])

    def test_policy_file_hash_and_nearest_log_size_are_recorded(self):
        policy = validated_policy()
        policy["size_recommendations"][1]["recommended_backend"] = "gpu_selected"
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "policy.json"
            raw = (json.dumps(policy, indent=2) + "\n").encode("utf-8")
            path.write_bytes(raw)
            loaded, digest = load_policy(path)
            self.assertEqual(loaded, policy)
            self.assertEqual(digest, hashlib.sha256(raw).hexdigest())
            for n, measured_n, backend in ((35, 32, "sparse_cpu"), (60, 64, "gpu_selected")):
                with self.subTest(n=n):
                    selection = select_backend(n, policy=path)
                    self.assertEqual(selection["selected_backend"], backend)
                    self.assertEqual(selection["policy_recommendation_N"], measured_n)
                    self.assertEqual(selection["policy_sha256"], digest)
                    self.assertIsNone(selection["fallback_reason"])

    def test_unavailable_selected_dependency_falls_back_only_in_auto(self):
        original_import = hessian_backends.import_module

        def missing_scipy(name):
            if name == "scipy.linalg":
                raise ImportError("independent test: SciPy deliberately unavailable")
            return original_import(name)

        u = .01*np.cos(np.arange(32))
        policy = validated_policy()
        with patch.object(hessian_backends, "import_module", side_effect=missing_scipy):
            with self.assertRaises(ImportError):
                solve(u, 0, .001, backend="sparse_cpu")
            automatic = solve(u, 0, .001, backend="auto", policy=policy)
        reference = solve(u, 0, .001, backend="dense_cpu")
        np.testing.assert_array_equal(automatic["eigenvalues"], reference["eigenvalues"])
        details = automatic["metadata"]
        self.assertEqual(details["policy_selected_backend"], "sparse_cpu")
        self.assertEqual(details["selected_backend"], "dense_cpu")
        self.assertIn("SciPy deliberately unavailable", details["fallback_reason"])
        self.assertIn("failed_backend_attempt", details)

    def test_validated_cpu_selection_matches_explicit_solver(self):
        policy = validated_policy()
        before = copy.deepcopy(policy)
        u = .07*np.sin(.7*np.arange(64))
        automatic = solve(u, 0, .013, backend="auto", policy=policy)
        explicit = solve(u, 0, .013, backend="sparse_cpu")
        dense = solve(u, 0, .013, backend="dense_cpu")
        np.testing.assert_allclose(automatic["eigenvalues"], explicit["eigenvalues"],
                                   rtol=0, atol=1e-14)
        np.testing.assert_allclose(automatic["eigenvalues"], dense["eigenvalues"],
                                   rtol=0, atol=3e-12)
        self.assertEqual(automatic["metadata"]["selected_backend"], "sparse_cpu")
        self.assertIsNone(automatic["metadata"]["fallback_reason"])
        self.assertEqual(automatic["classification"], dense["classification"])
        self.assertEqual(policy, before, "policy input must not be mutated")


@unittest.skipUnless(os.environ.get("FK_TEST_GPU") == "1", "set FK_TEST_GPU=1 to require CUDA tests")
class RequiredGpuCoverage(unittest.TestCase):
    def test_both_cuda_paths_run_and_produce_signed_double_precision_results(self):
        for backend in ("gpu_selected", "gpu_all"):
            with self.subTest(backend=backend):
                result = solve(np.full(16, .5), 0, .2, backend=backend)
                self.assertEqual(result["eigenvalues"].dtype, np.dtype(np.float64))
                self.assertLess(result["lambda_min"], -7.)
                self.assertEqual(result["classification"], "unstable")


if __name__ == "__main__":
    unittest.main(verbosity=2)
