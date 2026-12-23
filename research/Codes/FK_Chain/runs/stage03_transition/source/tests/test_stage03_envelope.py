"""Independent analytic/adversarial controls for finite-library selection."""
import json
import math
import random
import sys
import tempfile
import unittest
from decimal import Decimal, localcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
from stage03_envelope import analyze_groups, lower_hull


def row(j, energy, eps=0, N=128, g=0):
    return {"N": N, "j": j, "g": g, "energy": float(energy),
            "energy_decimal": str(energy), "energy_resolution": eps,
            "attempt_id": f"test_j{j}", "state_path": f"states/j{j}.csv"}


class EnvelopeTests(unittest.TestCase):
    def test_free_chain_crossings_and_quantization(self):
        rows = [row(j, Decimal(j*j) / 256) for j in range(12)]
        data = analyze_groups(rows, {"0": [0, .075]})
        for crossing in data["crossings"]:
            j = crossing["j_before"]
            self.assertEqual(crossing["j_after"], j+1)
            self.assertEqual(crossing["delta"], (2*j+1)/256)
            self.assertEqual(crossing["density_jump"], 1/128)
            self.assertEqual(crossing["energy_slope_jump"], -1/128)
        # Independent nearest-integer prediction at 100 fixed grid points.
        for q in range(100):
            delta = .075 * (q+.37)/100
            expected = int(math.floor(128*delta+.5))
            hit = [r for r in data["intervals"]
                   if r["delta_lo"] < delta < r["delta_hi"]]
            self.assertEqual([r["j"] for r in hit], [expected])
        self.assertTrue(data["summary"]["all_algorithm_checks_passed"])
        self.assertTrue(data["summary"]["all_sector_ranges_covered"])
        self.assertEqual(data["thresholds"][0]["nominal_first_selected_j"], 1)

    def test_exact_collinearity_is_preserved_and_jump_aggregated(self):
        rows = [row(j, Decimal(j) / 10) for j in range(5)]
        self.assertEqual([r["j"] for r in lower_hull(rows)], list(range(5)))
        data = analyze_groups(rows, {0: [0, .2]})
        self.assertEqual(len(data["crossings"]), 1)
        crossing = data["crossings"][0]
        self.assertEqual(crossing["tied_nominal_js"], list(range(5)))
        self.assertEqual(crossing["density_jump"], 4/128)
        zeros = [r["j"] for r in data["intervals"] if r["zero_width_tie"]]
        self.assertEqual(zeros, [1, 2, 3])
        self.assertEqual(data["thresholds"][0]["nominal_first_entry_js"], [1, 2, 3, 4])

    def test_signed_sub_float_collinearity_is_not_rounded_away(self):
        # This differs below float64 resolution but supplied decimal energies
        # retain the sign. A tolerance-based hull would silently erase it.
        above = [row(0, "0"), row(1, "1.000000000000000000000000000001"), row(2, "2")]
        below = [row(0, "0"), row(1, ".999999999999999999999999999999"), row(2, "2")]
        self.assertEqual([r["j"] for r in lower_hull(above)], [0, 2])
        self.assertEqual([r["j"] for r in lower_hull(below)], [0, 1, 2])

    def test_uncertain_skipped_sector_remains_possible(self):
        rows = [row(0, "0"), row(1, "0.101", eps=.003), row(2, ".2", eps=.001)]
        data = analyze_groups(rows, {0: [0, .2]})
        possible = {r["j"]: r for r in data["selections"]}
        self.assertIn(1, possible)
        self.assertFalse(possible[1]["on_nominal_hull"])
        self.assertLess(possible[1]["possible_delta_lo"], .1)
        self.assertGreater(possible[1]["possible_delta_hi"], .1)
        threshold = data["thresholds"][0]
        self.assertEqual(threshold["nominal_first_selected_j"], 2)
        self.assertEqual(threshold["possible_first_entry_js"], [1, 2])
        self.assertAlmostEqual(threshold["delta_c_lo"], .098)
        self.assertAlmostEqual(threshold["delta_c_hi"], .1005)

    def test_uncertain_intervals_against_energy_box_corners(self):
        rows = [row(0, "0"), row(1, ".08", .01), row(2, ".19", .02), row(3, ".32", .01)]
        data = analyze_groups(rows, {0: [0, .2]})
        possible = {r["j"]: r for r in data["selections"]}
        # Enumerate every corner of the three nonzero-sector energy box.
        # Every realized minimizing sector must lie in its reported interval.
        for bits in range(8):
            shifted = [0.] + [r["energy"] + (1 if bits & (1 << i) else -1)*r["energy_resolution"]
                              for i, r in enumerate(rows[1:])]
            for delta in [.013, .07, .09, .115, .143, .19]:
                values = [energy - j*delta for j, energy in enumerate(shifted)]
                j = min(range(4), key=values.__getitem__)
                interval = possible[j]
                self.assertLessEqual(interval["possible_delta_lo"], delta)
                self.assertGreaterEqual(interval["possible_delta_hi"], delta)

    def test_missing_sector_cannot_be_hidden_by_outer_sample(self):
        data = analyze_groups([row(0, 0), row(1, .02), row(6, .3)], {0: [0, .04]})
        missing = data["summary"]["groups"][0]["missing_potential_js"]
        self.assertIn(2, missing)
        self.assertFalse(data["summary"]["all_sector_ranges_covered"])
        self.assertFalse(data["thresholds"][0]["sector_range_covered_in_window"])

    def test_quadratic_bound_excludes_remote_missing_sectors(self):
        rows = [row(j, Decimal(j*j)/256) for j in range(4)]
        data = analyze_groups(rows, {0: [0, .02]})
        statuses = {r["j"]: r["status"] for r in data["coverage"]}
        self.assertEqual(statuses[4], "excluded_by_quadratic_bound")
        self.assertEqual(statuses[5], "excluded_by_quadratic_bound")
        self.assertTrue(data["summary"]["all_sector_ranges_covered"])

    def test_bound_equality_at_window_edge_is_not_excluded(self):
        # At delta=1/256 the missing free-chain j=1 can tie j=0.
        data = analyze_groups([row(0, 0)], {0: [0, 1/256]})
        candidate = next(r for r in data["coverage"] if r["j"] == 1)
        self.assertEqual(candidate["status"], "missing_potential_competitor")

    def test_negative_winding_is_analytically_irrelevant_for_positive_window(self):
        rows = [row(-1, .02), row(0, 0), row(1, .02), row(2, .05)]
        data = analyze_groups(rows, {0: [0, .1]})
        self.assertEqual(data["summary"]["groups"][0]["negative_sectors_excluded_analytically"], [-1])
        self.assertTrue(all(r["j"] >= 0 for r in data["intervals"]))

    def test_random_nonconvex_library_matches_exhaustive_minimization(self):
        rng = random.Random(103)
        rows = [row(0, 0)] + [row(j, j*j/256 + rng.random()*.03) for j in range(1, 14)]
        data = analyze_groups(rows, {0: [0, .12]})
        for _ in range(100):
            delta = rng.random()*.12
            expected = min(rows, key=lambda r: r["energy"] - delta*r["j"])["j"]
            matches = [r["j"] for r in data["intervals"] if r["delta_lo"] < delta < r["delta_hi"]]
            self.assertEqual(matches, [expected])
        self.assertTrue(data["summary"]["all_algorithm_checks_passed"])

    def test_crossing_energy_continuity_and_conjugate_slope(self):
        rows = [row(0, "0"), row(1, ".03"), row(2, ".09"), row(3, ".105")]
        data = analyze_groups(rows, {0: [0, .1]})
        lookup = {r["j"]: r for r in rows}
        for cross in data["crossings"]:
            a, b, delta = cross["j_before"], cross["j_after"], cross["delta"]
            energy_a = lookup[a]["energy"] - delta*a + 128*delta*delta/2
            energy_b = lookup[b]["energy"] - delta*b + 128*delta*delta/2
            self.assertAlmostEqual(energy_a, energy_b, places=14)
            self.assertAlmostEqual((delta-b/128)-(delta-a/128), cross["energy_slope_jump"])

    def test_output_json_and_csv_round_trip(self):
        rows = [row(j, Decimal(j*j)/256) for j in range(4)]
        with tempfile.TemporaryDirectory() as path:
            data = analyze_groups(rows, {0: [0, .02]}, out=path)
            loaded = json.loads((Path(path)/"envelope_analysis.json").read_text())
            self.assertEqual(loaded, data)
            self.assertTrue((Path(path)/"selection_resolution.csv").is_file())

    def test_invalid_inputs_rejected(self):
        for rows, windows in [([row(1, .1)], {0: [0, .1]}),
                              ([row(0, 0)], {0: [-.1, .1]}),
                              ([row(0, "NaN")], {0: [0, .1]}),
                              ([row(0, 0, -1)], {0: [0, .1]})]:
            with self.assertRaises(ValueError):
                analyze_groups(rows, windows)


if __name__ == "__main__":
    unittest.main()
