"""Physical and coverage controls for the independently expressed final audit."""
from decimal import Decimal, localcontext
import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from audit_stage03 import independent_fields, independent_mode_residual, _coverage_audit


class IndependentAuditControls(unittest.TestCase):
    def test_analytic_free_and_locked_states(self):
        n, j = 16, 3
        fields = independent_fields([j*i/n for i in range(n)], j, 0.)
        self.assertEqual(fields["energy"], j*j/(2*n))
        self.assertEqual(fields["max_force"], 0)
        self.assertEqual(fields["winding_error"], 0)
        self.assertEqual(independent_fields([0.]*n, 0, .01)["energy"], 0)

    def test_force_is_energy_derivative(self):
        u, j, g, h = [.13, .28, .59, .73], 1, .017, 1e-6
        # Scalar force formula at one chosen site, checked by centered energy.
        i = 2
        expected = u[i+1]-2*u[i]+u[i-1]-2*math.pi*g*math.sin(2*math.pi*u[i])
        plus, minus = u.copy(), u.copy()
        plus[i] += h; minus[i] -= h
        derivative = (independent_fields(plus, j, g)["energy"]
                      -independent_fields(minus, j, g)["energy"])/(2*h)
        self.assertAlmostEqual(-derivative, expected, places=9)

    def test_two_springs_and_signed_mode_corruption(self):
        vectors = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)
        checked = independent_mode_residual([0., 0.], 0, [0., 4.], vectors)
        self.assertLess(checked["residual_max"], 1e-15)
        corrupt = independent_mode_residual([0., 0.], 0, [0., -4.], vectors)
        self.assertGreater(corrupt["residual_max"], 7)

    def test_missing_vs_quadratically_excluded_sectors(self):
        rows = [{"j": 0, "energy": 0, "energy_resolution": 0},
                {"j": 2, "energy": .2, "energy_resolution": 0}]
        group = {"N": 8, "delta_min": 0, "delta_max": .3, "group_id": "control"}
        expected = ["calculated", "missing_potential_competitor", "calculated",
                    "excluded_by_quadratic_bound", "excluded_by_quadratic_bound"]
        records = [{"j": j, "status": status} for j, status in enumerate(expected)]
        checks = []
        with localcontext() as context:
            context.prec = 75
            _coverage_audit(rows, group, records, checks)
        self.assertTrue(all(row["passed"] for row in checks))
        records[1]["status"] = "excluded_by_quadratic_bound"
        checks = []
        _coverage_audit(rows, group, records, checks)
        self.assertTrue(any(not row["passed"] for row in checks))


if __name__ == "__main__":
    unittest.main()
