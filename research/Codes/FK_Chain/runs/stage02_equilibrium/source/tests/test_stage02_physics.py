"""Independent Stage 02 physics checks. Run with BLAS threads set to one."""
from __future__ import annotations

import csv
import os
from pathlib import Path
import sys
import unittest

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from stage02_physics import diagnostics, equivalent, evaluate, hessian, stability, twisted_shift


class Stage02PhysicsTests(unittest.TestCase):
    def test_free_chain_exact_energy_force_and_winding(self):
        n, j = 17, 3
        u = 0.173 + j*np.arange(n)/n
        d = evaluate(u, j, 0.0)
        self.assertAlmostEqual(d["energy"], j*j/(2*n), places=14)
        self.assertLess(d["max_force"], 1e-14)
        self.assertLess(abs(d["winding_error"]), 1e-16)
        np.testing.assert_allclose(d["bond"], 1+j/n, rtol=0, atol=1e-15)

    def test_exact_mismatch_reweighting_and_unchanged_force(self):
        u = np.arange(11)*2/11 + 0.173 + .19*np.sin(.73*np.arange(11))
        zero = evaluate(u, 2, .013)
        for delta in (-.31, .17, .42):
            d = evaluate(u, 2, .013, delta)
            self.assertAlmostEqual(d["energy"], zero["energy"]-2*delta+11*delta**2/2, places=14)
            self.assertAlmostEqual(d["reference_relative"], zero["energy"]-2*delta, places=14)
            np.testing.assert_array_equal(d["force"], zero["force"])

    def test_gradient_and_hessian_against_independent_finite_differences(self):
        n, j, g = 11, 2, .013
        u = .173 + j*np.arange(n)/n + .19*np.sin(.73*np.arange(n))
        h = 1e-5
        analytic = evaluate(u, j, g)
        numeric_gradient = np.empty(n)
        for i in range(n):
            perturbation = np.eye(n)[i]*h
            numeric_gradient[i] = (evaluate(u+perturbation, j, g)["energy"]-
                                   evaluate(u-perturbation, j, g)["energy"])/(2*h)
        np.testing.assert_allclose(numeric_gradient, -analytic["force"], rtol=0, atol=2e-10)
        v = np.sin(.31*np.arange(n)) + .2*np.cos(.87*np.arange(n))
        numeric_hv = -(evaluate(u+h*v, j, g)["force"]-evaluate(u-h*v, j, g)["force"])/(2*h)
        np.testing.assert_allclose(hessian(u, j, g)@v, numeric_hv, rtol=0, atol=5e-10)

    def test_n2_has_two_distinct_bonds(self):
        g, u = .013, np.array([.173, .419])
        expected = np.array([[2., -2.], [-2., 2.]])
        expected[np.diag_indices(2)] += 4*np.pi**2*g*np.cos(2*np.pi*u)
        np.testing.assert_allclose(hessian(u, 1, g), expected, rtol=0, atol=2e-16)
        self.assertAlmostEqual(evaluate([0., .5], 1, 0)["spring"], .25)

    def test_integer_translation_is_exact_symmetry(self):
        u = np.array([.13, .19, .4, .9, 1.1])
        a, b = evaluate(u, 1, .001), evaluate(u+3, 1, .001)
        self.assertAlmostEqual(a["energy"], b["energy"], places=15)
        np.testing.assert_allclose(a["force"], b["force"], rtol=0, atol=1e-15)
        # Forming u+3 rounds the represented fractional coordinate slightly.
        np.testing.assert_allclose(hessian(u, 1, .001), hessian(u+3, 1, .001), rtol=0, atol=2e-15)

    def test_kink_antikink_sign_symmetry(self):
        u = .1 + np.arange(19)*2/19 + .03*np.cos(np.arange(19))
        a, b = evaluate(u, 2, .001, .17), evaluate(-u, -2, .001, -.17)
        self.assertAlmostEqual(a["energy"], b["energy"], places=15)
        np.testing.assert_array_equal(a["force"], -b["force"])
        np.testing.assert_array_equal(hessian(u, 2, .001), hessian(-u, -2, .001))

    def test_locked_spectrum_and_residuals(self):
        g, n = .001, 32
        result = stability(np.zeros(n), 0, g)
        expected = np.sort(4*np.sin(np.pi*np.arange(n)/n)**2 + 4*np.pi**2*g)[:8]
        np.testing.assert_allclose(result["eigenvalues"], expected, rtol=0, atol=1e-14)
        self.assertEqual(result["classification"], "positive_curvature")
        self.assertTrue(result["force_converged"])
        self.assertLess(result["residual_max"], 1e-14)
        self.assertLess(result["orthogonality_error"], 3e-15)

    def test_free_zero_mode_remains_signed_soft_unresolved(self):
        result = stability(np.arange(32)/32, 1, 0)
        self.assertEqual(result["classification"], "soft_unresolved")
        self.assertLess(abs(result["lambda_min"]), 1e-14)
        self.assertGreaterEqual(result["screening_threshold"], 1e-9)
        self.assertIn("not a rigorous", result["screening_note"])

    def test_stationarity_is_separate_from_positive_curvature(self):
        result = stability(np.full(16, .1), 0, .001)
        self.assertEqual(result["classification"], "positive_curvature")
        self.assertFalse(result["force_converged"])

    def test_archived_site_saddle_and_bond_minimum(self):
        folder = ROOT / "runs" / "stage01_baseline"
        arrays = {}
        for label in ("site", "bond"):
            path = folder / f"config_kink_g1e2_{label}.csv"
            self.assertTrue(path.is_file(), f"benchmark configuration missing: {path}")
            with path.open(newline="") as handle:
                arrays[label] = np.array([float(row["u"]) for row in csv.DictReader(handle)])
        site = stability(arrays["site"], 1, .01)
        bond = stability(arrays["bond"], 1, .01)
        self.assertTrue(site["force_converged"] and bond["force_converged"])
        self.assertEqual(site["classification"], "unstable")
        self.assertEqual(bond["classification"], "positive_curvature")
        self.assertAlmostEqual(site["lambda_min"], -.000323886078524, places=13)
        self.assertAlmostEqual(bond["lambda_min"], .000324082626819, places=13)
        direction = site["eigenvectors"][:, 0]
        energy = evaluate(arrays["site"], 1, .01)["energy"]
        for sign in (-1, 1):
            self.assertLess(evaluate(arrays["site"]+sign*.001*direction, 1, .01)["energy"], energy)

    def test_equivalence_discrete_cyclic_and_integer_symmetries(self):
        u = np.array([.01, .08, .42, .81, .97])
        shifted = twisted_shift(u, 1, 3)+2
        d = equivalent(u, shifted, 1)
        self.assertTrue(d["equivalent"])
        np.testing.assert_allclose(u, twisted_shift(shifted, 1, d["shift"])+d["integer_offset"], atol=1e-15)
        self.assertIsInstance(d["integer_offset"], int)
        self.assertFalse(equivalent(u, u+.5, 1)["equivalent"])
        self.assertFalse(equivalent(u, u+.013, 1)["equivalent"])

    def test_twisted_shifts_include_negative_and_multiple_cells(self):
        u = np.array([.1, .4, .8])
        np.testing.assert_allclose(twisted_shift(u, 1, -1), [-.2, .1, .4], atol=1e-15)
        np.testing.assert_allclose(twisted_shift(u, 1, 7), [2.4, 2.8, 3.1], atol=1e-15)

    def test_cyclic_boundary_defect_and_signed_net_crossing(self):
        d = diagnostics([.65, .70, .80, 1.00, 1.20], 1, .001)
        self.assertEqual(d["net_crossings"], 1)
        self.assertEqual(len(d["defects"]), 1)
        self.assertEqual(d["defects"][0]["segment"], 4)
        self.assertAlmostEqual(d["defects"][0]["center"], 4+2/3)
        anti = diagnostics(-np.array([.65, .70, .80, 1.00, 1.20]), -1, .001)
        self.assertEqual(anti["net_crossings"], -1)
        self.assertEqual(anti["defects"][0]["sign"], -1)

    def test_vertex_crossing_is_counted_once(self):
        d = diagnostics([0., .25, .5, .75], 1, .001)
        self.assertEqual(d["absolute_crossings"], 1)
        self.assertEqual(d["defects"][0]["center"], 2)
        self.assertTrue(d["defects"][0]["at_vertex"])
        self.assertFalse(d["defect_interpretation_ambiguous"])

    def test_crossing_net_winding_for_nonmonotone_and_relabelled_profiles(self):
        rng = np.random.default_rng(293)
        for n in (2, 7, 19):
            for j in (-1, 0, 1, 3):
                u = rng.normal(size=n)*2+.193+j*np.arange(n)/n
                for shifted in (u, twisted_shift(u, j, -2)+3):
                    d = diagnostics(shifted, j, .001)
                    self.assertEqual(d["net_crossings"], j)
                    self.assertTrue(d["net_crossings_match_winding"])

    def test_repeated_crossings_and_touches_are_flagged(self):
        d = diagnostics([0., .8, .2, .9], 0, .001)
        self.assertEqual(d["net_crossings"], 0)
        self.assertEqual(d["absolute_crossings"], 4)
        self.assertTrue(d["repeated_crossings"])
        self.assertTrue(d["defect_interpretation_ambiguous"])
        touching = diagnostics([0., .5, .1, 0.], 0, .001)
        self.assertEqual(touching["absolute_crossings"], 0)
        self.assertTrue(touching["defect_interpretation_ambiguous"])
        self.assertEqual(touching["crossing_ambiguities"][0]["reason"], "half_level_touch_without_crossing")

    def test_arithmetic_primitive_cell_does_not_impose_repetition(self):
        u = 2*np.arange(12)/12
        d = diagnostics(u, 2, .001)
        self.assertEqual((d["gcd_N_M"], d["reduced_N"], d["reduced_M"], d["reduced_j"]), (2, 6, 7, 1))
        self.assertLess(d["primitive_repeat_max_error"], 1e-15)
        changed = u.copy(); changed[2] += .03
        e = diagnostics(changed, 2, .001)
        self.assertAlmostEqual(e["primitive_repeat_max_error"], .03)
        self.assertAlmostEqual(float(np.sum(d["local_energy"])), evaluate(u, 2, .001)["energy"])

    def test_invalid_states_are_rejected(self):
        for u, j, g in (([0], 0, .001), ([0., np.nan], 0, .001), ([0, 0], -2, .001),
                        ([0, 0], .5, .001), ([0, 0], True, .001), ([0, 0], 0, -.1)):
            with self.assertRaises(ValueError):
                evaluate(u, j, g)
        with self.assertRaises(ValueError):
            stability([0, 0], 0, .001, force_tolerance=0)
        with self.assertRaises(ValueError):
            equivalent([0, 0], [0, 0, 0], 0)


if __name__ == "__main__":
    unittest.main(verbosity=2)
