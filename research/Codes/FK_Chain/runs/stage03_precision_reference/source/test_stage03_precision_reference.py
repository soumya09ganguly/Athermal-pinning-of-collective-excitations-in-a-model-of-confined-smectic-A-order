"""Analytic, differential and precision controls for the optional MP branch."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from stage03_precision_reference import (_context, full_energy, full_gradient,
    precision_pair, reduced_equations, reflected_full, run_reference_campaign,
    solve_stationary, tridiagonal_solve)


@unittest.skipUnless(importlib.util.find_spec("mpmath"), "optional mpmath dependency unavailable")
class PrecisionReferenceTests(unittest.TestCase):
    def test_reduced_equations_equal_full_half_and_omitted_equations(self):
        mp = _context(80)
        g = mp.mpf(".01")
        half = list(map(mp.mpf, (".02", ".10", ".28", ".45")))
        full = reflected_full(half)
        force, _ = reduced_equations(half, g, mp)
        independent = full_gradient(full, g, mp)
        self.assertLess(max(abs(a-b) for a,b in zip(force, independent)), mp.mpf("1e-78"))
        self.assertLess(max(abs(independent[i]+independent[-1-i]) for i in range(4)), mp.mpf("1e-78"))

    def test_reduced_gradient_is_half_energy_gradient_and_jacobian_matches_difference(self):
        mp = _context(80)
        g, step = mp.mpf(".01"), mp.mpf("1e-20")
        half = list(map(mp.mpf, (".02", ".10", ".28", ".45")))
        force, diagonal = reduced_equations(half, g, mp)
        for column in range(len(half)):
            plus, minus = half.copy(), half.copy()
            plus[column] += step; minus[column] -= step
            energy_gradient = (full_energy(reflected_full(plus), g, mp)
                               -full_energy(reflected_full(minus), g, mp))/(2*step)
            self.assertLess(abs(energy_gradient-2*force[column]), mp.mpf("1e-38"))
            plus_force, _ = reduced_equations(plus, g, mp)
            minus_force, _ = reduced_equations(minus, g, mp)
            for row in range(len(half)):
                expected = diagonal[row] if row == column else -1 if abs(row-column) == 1 else 0
                measured = (plus_force[row]-minus_force[row])/(2*step)
                self.assertLess(abs(measured-expected), mp.mpf("1e-38"))

    def test_thomas_solution_known_vector_and_general_residual(self):
        mp = _context(80)
        solution = tridiagonal_solve(list(map(mp.mpf, (3, 2, 3))), list(map(mp.mpf, (1, 0, 1))), mp)
        self.assertTrue(all(abs(value-mp.mpf(".5")) < mp.mpf("1e-79") for value in solution))
        diagonal = list(map(mp.mpf, ("2.1", "2.3", "2.2", "3.1", "4.2")))
        rhs = list(map(mp.mpf, (".1", ".7", "-.5", "1.2", ".3")))
        solution = tridiagonal_solve(diagonal, rhs, mp)
        residual = []
        for i in range(len(rhs)):
            value = diagonal[i]*solution[i]-rhs[i]
            if i: value -= solution[i-1]
            if i+1 < len(rhs): value -= solution[i+1]
            residual.append(abs(value))
        self.assertLess(max(residual), mp.mpf("1e-78"))

    def test_small_precision_pair_converges_and_preserves_all_full_forces(self):
        pair = precision_pair(32, ".01", dps=50)
        mp = _context(100)
        for label in ("low", "high"):
            result = pair[label]
            self.assertTrue(result["converged"])
            self.assertTrue(result["full_force_check_passed"])
            self.assertEqual(result["j"], 1)
            self.assertEqual(len(result["coordinates_decimal"]), 32)
        self.assertLess(mp.mpf(pair["energy_precision_change_decimal"]), mp.mpf("1e-45"))
        self.assertLess(mp.mpf(pair["high"]["max_force_decimal"]), mp.mpf("1e-80"))
        self.assertGreater(mp.mpf(pair["energy_allowance_decimal"]), 0)
        self.assertNotEqual(pair["high"]["nominal_g_decimal_input"], pair["high"]["float64_g_exact_decimal"])

    def test_free_coupling_odd_sizes_and_insufficient_precision_rejected(self):
        for n, g, digits in ((31, .01, 50), (2, .01, 50), (32, 0, 50),
                              (32, -.01, 50), (32, .01, 20)):
            with self.assertRaises(ValueError):
                solve_stationary(n, g, digits)

    def test_projection_is_explicit_and_does_not_claim_an_unrestricted_solve(self):
        mp = _context(60)
        width = 1/(2*mp.pi*mp.sqrt(mp.mpf(".01")))
        initial = [2/mp.pi*mp.atan(mp.exp((i-mp.mpf("15.5"))/width))+mp.mpf(".013")
                   for i in range(32)]
        result = solve_stationary(32, ".01", 50, initial_full=initial)
        self.assertTrue(result["converged"])
        self.assertGreater(mp.mpf(result["initial_projection_max_decimal"]), 0)
        self.assertIn("restriction", result)
        self.assertIn("restricted", result["scope"])

    def test_campaign_guard_requires_a_larger_finite_reference(self):
        with tempfile.TemporaryDirectory() as temporary:
            with self.assertRaises(ValueError):
                run_reference_campaign([{"g": .01, "periods": [32], "reference_N": 32, "dps": 50}],
                                       Path(temporary)/"reference", stability_backend=None)


if __name__ == "__main__":
    unittest.main(verbosity=2)
