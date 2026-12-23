"""Independent synthetic controls for resolved static dilute-onset benchmarks."""
from __future__ import annotations

from decimal import Decimal, localcontext
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from stage03_onset import analyze_onset, finite_model_crossing, inverse_log_density
from stage03_spatial import discrete_tail_length


def sector(n, j, g, energy, eps="1e-28"):
    return {"N": n, "j": j, "g": g, "energy": float(energy),
            "energy_decimal": str(energy), "energy_resolution": eps,
            "sector_id": f"N{n}_j{j}_g{g}", "attempt_id": f"synthetic_{n}_{j}",
            "state_sha256": "synthetic_no_state_read"}


def exponential_library(js=range(2, 36), n=512, g=.001, amplitude=.15, xi=None, eps="1e-28"):
    xi = discrete_tail_length(g) if xi is None else xi
    energy = Decimal("0.04")
    rows = []
    with localcontext() as context:
        context.prec = 70
        for size, charges in ((n, [0, 1, *js]), (2*n, [0, 1]), (4*n, [0, 1])):
            for j in charges:
                interaction = (Decimal(str(amplitude))*Decimal(j)
                               *Decimal(str(math.exp(-size/(xi*j))))) if j else Decimal(0)
                rows.append(sector(size, j, g, j*energy+interaction, eps))
        lookup = {row["j"]: row for row in rows if row["N"] == n}
        crossings = []
        for j in sorted(lookup):
            if j+1 not in lookup:
                continue
            a, b = lookup[j], lookup[j+1]
            delta = Decimal(b["energy_decimal"])-Decimal(a["energy_decimal"])
            crossings.append({"N": n, "g": g, "j_before": j, "j_after": j+1,
                              "delta": float(delta), "delta_decimal": str(delta),
                              "delta_resolution": 2*float(eps)})
    return rows, {"crossings": crossings}


class OnsetTests(unittest.TestCase):
    def test_synthetic_exponential_recovers_amplitude_and_independent_width(self):
        rows, envelope = exponential_library()
        result = analyze_onset(rows, envelope)
        fixed = [fit for fit in result["fits"] if fit["status"] == "resolved"
                 and fit["model"] == "exponential_fixed_xi"]
        fitted = [fit for fit in result["fits"] if fit["status"] == "resolved"
                  and fit["model"] == "exponential_fitted_xi"]
        self.assertEqual(len(fixed), 6)
        self.assertEqual(len(fitted), 6)
        xi = discrete_tail_length(.001)
        for fit in fixed+fitted:
            self.assertAlmostEqual(fit["amplitude"], .15, places=12)
            self.assertAlmostEqual(fit["xi_fit"], xi, places=12)
            self.assertLess(fit["log_residual_rms"], 1e-12)
        self.assertTrue(all(row["passed"] for row in result["checks"]))

    def test_free_width_fit_detects_changed_interaction_width(self):
        xi = discrete_tail_length(.001)
        rows, envelope = exponential_library(xi=1.13*xi)
        result = analyze_onset(rows, envelope)
        fitted = [fit for fit in result["fits"] if fit["status"] == "resolved"
                  and fit["model"] == "exponential_fitted_xi"]
        fixed = [fit for fit in result["fits"] if fit["status"] == "resolved"
                 and fit["model"] == "exponential_fixed_xi"]
        self.assertTrue(fitted)
        self.assertTrue(all(abs(fit["relative_xi_difference"]-.13) < 1e-12 for fit in fitted))
        self.assertTrue(all(fit["log_residual_rms"] > .1 for fit in fixed))

    def test_models_use_identical_points_and_power_exponent_is_not_critical(self):
        rows, envelope = exponential_library()
        result = analyze_onset(rows, envelope)
        for separation in (4., 5., 6.):
            for signal in (20., 100.):
                fits = [fit for fit in result["fits"] if fit["N"] == 512
                        and fit["separation_cutoff_xi"] == separation
                        and fit["signal_to_budget_cutoff"] == signal]
                self.assertEqual(len(fits), 3)
                self.assertTrue(all(fit["j_values"] == fits[0]["j_values"] for fit in fits))
                self.assertTrue(all(not fit["power_exponent_is_critical_exponent"] for fit in fits))
                power = next(fit for fit in fits if fit["model"] == "power_interaction_energy")
                self.assertGreater(power["log_residual_rms"], .1)

    def test_decimal_interaction_survives_float_energy_cancellation(self):
        rows, envelope = exponential_library()
        result = analyze_onset(rows, envelope)
        row = next(row for row in result["data"] if row["N"] == 512 and row["j"] == 2)
        expected = .15*math.exp(-512/(2*discrete_tail_length(.001)))
        self.assertGreater(row["interaction_excess"], 0)
        self.assertLess(row["interaction_excess"], 1e-20)
        self.assertLess(abs(row["interaction_excess"]/expected-1), 1e-12)
        float_c2 = next(r["energy"] for r in rows if r["N"] == 512 and r["j"] == 2)
        self.assertEqual(float_c2-2*.04, 0.)

    def test_exact_finite_crossings_match_control_but_not_derivative_substitute(self):
        rows, envelope = exponential_library()
        result = analyze_onset(rows, envelope)
        predictions = result["crossing_predictions"]
        self.assertTrue(predictions)
        self.assertTrue(all(abs(row["delta_residual"]) < 1e-15 for row in predictions))
        xi = discrete_tail_length(.001)
        exact = finite_model_crossing(512, 8, 9, .04, .15, xi)
        s = 8/512
        derivative_excess = .15*(1+1/(xi*s))*math.exp(-1/(xi*s))
        self.assertGreater(abs(exact["delta_excess"]-derivative_excess), .1*derivative_excess)

    def test_inverse_log_root_keeps_logarithmic_correction(self):
        xi, amplitude = 15.9, .05
        for s in (.001, .003, .008, .01):
            x = 1/(xi*s)
            excess = amplitude*(1+x)*math.exp(-x)
            recovered = inverse_log_density(excess, amplitude, xi)
            self.assertAlmostEqual(recovered/s, 1., places=13)
        self.assertEqual(inverse_log_density(0, amplitude, xi), 0)
        for excess in (-.001, amplitude, 2*amplitude):
            with self.assertRaises(ValueError):
                inverse_log_density(excess, amplitude, xi)
        # A ratio underflows, but the logarithmic equation remains regular.
        self.assertGreater(inverse_log_density(1e-200, 1e300, xi), 0.)

    def test_unresolved_interactions_are_excluded_without_false_fit(self):
        rows, envelope = exponential_library(eps="0.01")
        result = analyze_onset(rows, envelope)
        self.assertEqual(result["summary"]["resolved_fit_count"], 0)
        self.assertTrue(all(not row["eligible_base_window"] for row in result["data"]))
        self.assertGreater(result["summary"]["exclusion_reason_counts"]["interaction_not_20_times_empirical_budget"], 0)

    def test_free_chain_produces_no_locked_exponential_fit(self):
        rows = [sector(n, j, 0, Decimal(j*j)/(2*n)) for n in (128, 256) for j in range(16)]
        result = analyze_onset(rows, {"crossings": []})
        self.assertEqual(result["summary"]["resolved_fit_count"], 0)
        self.assertFalse(result["references"])
        self.assertTrue(all(row["exclusion_reasons"] == ["free_chain_has_no_locked_exponential_tail"]
                            for row in result["data"]))

    def test_exact_linear_branches_do_not_create_interaction_fit(self):
        rows = [sector(n, j, .001, Decimal(j)*Decimal(".04"))
                for n in (512, 1024) for j in range(20)]
        result = analyze_onset(rows, {})
        self.assertEqual(result["summary"]["resolved_fit_count"], 0)
        self.assertTrue(all("nonpositive_or_unrepresented_interaction" in row["exclusion_reasons"]
                            for row in result["data"]))

    def test_single_isolated_size_is_explicitly_insufficient(self):
        rows, envelope = exponential_library()
        rows = [row for row in rows if row["N"] == 512]
        result = analyze_onset(rows, envelope)
        self.assertEqual(result["summary"]["resolved_fit_count"], 0)
        self.assertEqual(result["references"][0]["status"], "single_isolated_size_only")
        self.assertTrue(all("isolated_reference_lacks_size_comparison" in row["exclusion_reasons"]
                            for row in result["data"]))

    def test_short_reference_is_not_assumed_isolated(self):
        rows = [sector(n, j, .0001, Decimal(j)*Decimal(".0127"))
                for n in (64, 128) for j in range(10)]
        result = analyze_onset(rows, {})
        self.assertEqual(result["references"][0]["status"], "no_sufficiently_isolated_j1_state")
        self.assertEqual(result["summary"]["resolved_fit_count"], 0)

    def test_fewer_than_five_resolved_points_are_not_fitted(self):
        rows, envelope = exponential_library(js=range(8, 12))
        result = analyze_onset(rows, envelope)
        self.assertEqual(result["summary"]["resolved_fit_count"], 0)
        self.assertTrue(all(fit["status"] == "fewer_than_five_resolved_points" for fit in result["fits"]))

    def test_adjacent_size_change_is_retained_in_reference_budget(self):
        rows, envelope = exponential_library()
        for row in rows:
            if row["N"] == 1024 and row["j"] == 1:
                row["energy_decimal"] = ".0400001"
                row["energy"] = float(row["energy_decimal"])
        result = analyze_onset(rows, envelope)
        reference = result["references"][0]
        self.assertAlmostEqual(reference["adjacent_size_energy_difference"], 1e-7, places=18)
        self.assertGreaterEqual(reference["energy_resolution"], 1e-7)
        self.assertTrue(reference["adjacent_size_difference_resolved"])
        self.assertTrue(all(row["interaction_budget"] >= 1e-7 for row in result["data"]))

    def test_near_collinear_local_branches_are_explicitly_excluded(self):
        rows, envelope = exponential_library()
        lookup = {row["j"]: row for row in rows if row["N"] == 512}
        with localcontext() as context:
            context.prec = 70
            value = (Decimal(lookup[9]["energy_decimal"])+Decimal(lookup[11]["energy_decimal"]))/2
            lookup[10]["energy_decimal"] = str(value)
            lookup[10]["energy"] = float(value)
        result = analyze_onset(rows, envelope)
        row = next(row for row in result["data"] if row["N"] == 512 and row["j"] == 10)
        self.assertIn("local_branch_difference_unresolved", row["exclusion_reasons"])
        self.assertTrue(row["local_branch_excluded"])
        self.assertTrue(all(10 not in fit.get("j_values", []) for fit in result["fits"] if fit["N"] == 512))

    def test_outputs_roundtrip_with_plot_payload_and_no_statistical_claims(self):
        rows, envelope = exponential_library()
        with tempfile.TemporaryDirectory() as path:
            result = analyze_onset(rows, envelope, path)
            loaded = json.loads((Path(path)/"onset_analysis.json").read_text())
            self.assertEqual(result, loaded)
            self.assertTrue((Path(path)/"fit_crossing_predictions.csv").is_file())
            self.assertTrue(result["curves"])
            self.assertTrue(result["plots"])
            self.assertTrue(all(not fit["residuals_are_statistical_errors"] for fit in result["fits"]
                                if fit["status"] == "resolved"))

    def test_invalid_energy_budget_and_parameters_rejected(self):
        for row in (sector(1, 0, .001, 0), sector(16, 2, -.001, .1),
                    sector(16, 2, .001, .1, "-1e-9"), sector(16, 2, .001, "NaN")):
            with self.assertRaises(ValueError):
                analyze_onset([row], {})


if __name__ == "__main__":
    unittest.main(verbosity=2)
