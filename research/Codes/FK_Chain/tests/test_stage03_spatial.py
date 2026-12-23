"""Static spatial validation against geometry and independent analytic controls."""
from __future__ import annotations

import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/"analysis"))
from stage02_physics import diagnostics, evaluate, twisted_shift
from stage03_spatial import (analyze_spatial, cyclic_autocorrelation, cyclic_center_error, cyclic_gaps,
                             discrete_tail_length, fit_isolated_tails,
                             independent_crossings, repetition_diagnostics,
                             static_response_control)


class SpatialTests(unittest.TestCase):
    def test_independent_signed_counts_nonmonotone_and_cyclic(self):
        rng = np.random.default_rng(197)
        for n in (2, 7, 31):
            for j in (-1, 0, 1, 4):
                if n+j <= 0:
                    continue
                u = rng.normal(size=n)*1.3 + j*np.arange(n)/n + .193
                for v in (u, twisted_shift(u, j, -3)+2):
                    independent = independent_crossings(v, j)
                    primary = diagnostics(v, j, .01)
                    self.assertEqual(independent["net"], j)
                    self.assertEqual(len(independent["events"]), primary["absolute_crossings"])
                    self.assertEqual(sum(item["sign"] for item in independent["events"]), j)

    def test_exact_vertex_and_boundary_crossings(self):
        cases = ((np.array([0., .25, .5, .75]), 1),
                 (np.array([.5, .7, .9, 1.2]), 1),
                 (np.array([.65, .7, .8, 1., 1.2]), 1))
        for u, j in cases:
            for v, winding in ((u, j), (-u, -j)):
                first = independent_crossings(v, winding)
                second = diagnostics(v, winding, .01)
                self.assertEqual(first["net"], winding)
                np.testing.assert_allclose(sorted(d["center_index"] for d in first["events"]),
                                           sorted(d["center_index"] for d in second["defects"]), atol=1e-14)

    def test_touch_ambiguity_not_mistaken_for_defect_pair(self):
        u = np.array([0., .5, .1, 0.])
        self.assertEqual(independent_crossings(u, 0)["net"], 0)
        self.assertTrue(diagnostics(u, 0, .01)["defect_interpretation_ambiguous"])

    def test_cyclic_gaps_include_seam_and_physical_period(self):
        np.testing.assert_array_equal(cyclic_gaps([1., 4., 8.], 10), [3., 4., 3.])
        np.testing.assert_array_equal(cyclic_gaps([3.2], 13), [13.])
        self.assertEqual(len(cyclic_gaps([], 10)), 0)
        self.assertAlmostEqual(float(np.sum(cyclic_gaps([-2., 4., 14.], 13))), 13)

    def test_center_comparison_wraps_roundoff_across_seam(self):
        first, second = [0., 32., 64., 96.], [32., 64., 96., 128.-1e-12]
        self.assertLess(cyclic_center_error(first, second, 128), 2e-12)
        self.assertGreater(cyclic_center_error(first, [1., 32., 64., 96.], 128), .9)

    def test_half_level_fraction_is_preserved_when_adding_winding_at_seam(self):
        n, j = 512, 31
        u = np.arange(n, dtype=float)*j/n+np.nextafter(.5, 0.)
        # The float64 endpoint loses the tiny negative fractional displacement.
        self.assertEqual(u[0]+j, 31.5)
        independent = independent_crossings(u, j)
        primary = diagnostics(u, j, .001)
        self.assertEqual(independent["net"], j)
        self.assertEqual(len(independent["events"]), j)
        self.assertEqual(primary["absolute_crossings"], j)
        self.assertLess(cyclic_center_error([r["center_index"] for r in independent["events"]],
                                           [r["center_index"] for r in primary["defects"]], n), 1e-10)

    def test_autocorrelation_fft_normalization_has_known_amplitude(self):
        n, amplitude, mode = 63, .17, 4
        strain = .3+amplitude*np.cos(2*np.pi*mode*np.arange(n)/n)
        result = cyclic_autocorrelation(strain)
        expected = .5*amplitude**2*np.cos(2*np.pi*mode*np.arange(n)/n)
        np.testing.assert_allclose(result["correlation"], expected, atol=5e-17, rtol=0)
        self.assertLess(result["max_direct_error"], result["tolerance"])
        constant = cyclic_autocorrelation(np.full(32, .25))
        np.testing.assert_array_equal(constant["correlation"], np.zeros(32))

    def test_arithmetic_cell_and_actual_cell_are_separate(self):
        n, j = 24, 4
        u = j*np.arange(n)/n+.013*np.sin(2*np.pi*np.arange(n)/6)
        first = repetition_diagnostics(u, j)
        self.assertEqual(first["candidate_cell_N"], 6)
        self.assertEqual(first["measured_repeat_N"], 6)
        changed = u.copy(); changed[2] += .02
        second = repetition_diagnostics(changed, j)
        self.assertAlmostEqual(second["candidate_repeat_max_error"], .02)
        self.assertEqual(second["measured_repeat_N"], n)

    def test_tail_length_solves_discrete_recurrence(self):
        for g in (1e-16, 1e-5, .001, .01, 1.):
            xi = discrete_tail_length(g)
            q = math.exp(-1/xi)
            self.assertLess(abs(q*q-(2+4*math.pi**2*g)*q+1), 5e-15)
        with self.assertRaises(ValueError):
            discrete_tail_length(0)

    def test_isolated_tail_fit_recovers_prescribed_decay_and_window_spread(self):
        n, g = 256, .001
        xi = discrete_tail_length(g)
        center = 127.5
        u = (2/np.pi)*np.arctan(np.exp((np.arange(n)-center)/xi))
        result = fit_isolated_tails(u, 1, g, center, 1e-14, "synthetic")
        self.assertEqual(result["status"], "resolved")
        self.assertEqual(len(result["fits"]), 12)
        fits = [row for row in result["fits"] if row["status"] == "resolved"]
        self.assertGreaterEqual(len(fits), 8)
        self.assertLess(max(row["relative_xi_error"] for row in fits), .001)
        self.assertTrue(all(row["sample_count"] >= 6 for row in fits))
        self.assertTrue(all(row["amplitude_lower"] >= result["floor"] for row in fits))

    def test_tail_fits_stop_when_isolation_or_precision_is_missing(self):
        short = fit_isolated_tails(np.linspace(0, 1, 16), 1, .001, 7.5, 1e-14)
        self.assertEqual(short["status"], "insufficient_separation_N_less_than_20_xi")
        n, g = 128, .01
        u = (2/np.pi)*np.arctan(np.exp((np.arange(n)-63.5)/discrete_tail_length(g)))
        unresolved = fit_isolated_tails(u, 1, g, 63.5, .01)
        self.assertEqual(unresolved["status"], "no_resolved_fit")
        self.assertTrue(all(row["status"] != "resolved" for row in unresolved["fits"]))

    def test_tail_fit_does_not_resume_in_noise_beyond_first_floor(self):
        n, g, center = 256, .01, 127.5
        u = (2/np.pi)*np.arctan(np.exp((np.arange(n)-center)/discrete_tail_length(g)))
        u[200] = 1.-1e-4  # a remote spike after the true tail has reached its floor
        result = fit_isolated_tails(u, 1, g, center, 1e-14)
        fits = [row for row in result["fits"] if row["status"] == "resolved"]
        self.assertTrue(fits)
        self.assertTrue(all(row["distance_max"] < 60 for row in fits))

    def test_static_response_fft_matches_periodic_exponential_and_forcing(self):
        for n in (2, 17, 128):
            for g in (1e-5, .001, .01):
                control = static_response_control(n, g)
                self.assertLess(control["residual_max"], control["tolerance"])
                self.assertLess(control["analytic_max_error"], control["tolerance"])
                # Summing H eta=f removes the springs: alpha*sum eta=1.
                self.assertAlmostEqual(4*math.pi**2*g*float(np.sum(control["response"])), 1., places=12)
                np.testing.assert_allclose(control["response"][1:], control["response"][:0:-1], atol=2e-12)
        with self.assertRaises(ValueError):
            static_response_control(16, 0)

    @staticmethod
    def _write_sector(folder, u, j=1, g=.01):
        path = folder/"state.csv"
        with path.open("w", newline="") as handle:
            writer = csv.writer(handle)
            writer.writerow(["index", "u"])
            writer.writerows((k, format(float(value), ".17g")) for k, value in enumerate(u))
        return {"sector_id": "test_sector", "N": len(u), "j": j, "g": g,
                "energy": evaluate(u, j, g)["energy"], "energy_resolution": 1e-12,
                "attempt_id": "synthetic_geometry", "state_path": "state.csv",
                "state_sha256": hashlib.sha256(path.read_bytes()).hexdigest()}

    def test_full_analysis_outputs_json_and_profiles_with_independent_checks(self):
        with tempfile.TemporaryDirectory() as name:
            out = Path(name)
            u = np.arange(32)/32 + .03*np.sin(2*np.pi*np.arange(32)/32)
            sector = self._write_sector(out, u)
            result = analyze_spatial([sector], out)
            json.dumps(result, allow_nan=False)
            self.assertTrue(all(row["passed"] for row in result["checks"]))
            row = result["summary"][0]
            self.assertEqual(row["absolute_crossings"], 1)
            self.assertEqual(row["L_over_b"], 33)
            self.assertEqual(row["imposed_index_spacing_N_over_abs_j"], 32)
            self.assertEqual(row["physical_gap_mean"], 33)
            arrays = np.load(out/result["profiles"]["test_sector"])
            np.testing.assert_array_equal(arrays["u"], u)
            self.assertEqual(len(result["response"]), 1)

    def test_full_analysis_rejects_modified_state_hash(self):
        with tempfile.TemporaryDirectory() as name:
            out = Path(name)
            sector = self._write_sector(out, np.arange(16)/16)
            sector["state_sha256"] = "0"*64
            with self.assertRaisesRegex(ValueError, "hash mismatch"):
                analyze_spatial([sector], out)


if __name__ == "__main__":
    unittest.main(verbosity=2)
