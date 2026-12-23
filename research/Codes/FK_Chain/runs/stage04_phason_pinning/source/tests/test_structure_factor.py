"""Independent analytic and convergence checks for static density spectra."""
import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from structure_factor import (analyze_static, cic_assignment, cic_structure_factor,
                              particle_structure_factor, physical_positions,
                              point_structure_factor, soliton_structure_factor,
                              topological_structure_factor)


class StructureFactorTests(unittest.TestCase):
    def test_uniform_commensurate_chain_bragg_selection(self):
        n = 32
        k = np.array([-64, -33, -32, -1, 0, 1, 31, 32, 33, 64])
        result = particle_structure_factor(np.zeros(n), 0, k)
        expected = np.where(k % n == 0, n, 0)
        np.testing.assert_allclose(result["S"], expected, atol=2e-24, rtol=2e-14)
        self.assertEqual(result["S"][k.tolist().index(0)], n)

    def test_uniform_twisted_chain_has_physical_ring_selection(self):
        n, j, b = 35, 6, 1.7
        u = j*np.arange(n)/n + .173
        k = np.arange(-2*n, 2*n+1)
        result = particle_structure_factor(u, j, k, b=b)
        np.testing.assert_allclose(result["S"], np.where(k % n == 0, n, 0),
                                   atol=3e-25, rtol=2e-14)
        x, length = physical_positions(u, j, b=b)
        self.assertAlmostEqual(length, b*(n+j))
        np.testing.assert_allclose(np.diff(x), b*(n+j)/n, atol=2e-14)
        self.assertAlmostEqual(result["Q"][np.where(k == n)[0][0]], 2*np.pi*n/length)

    def test_point_power_invariant_under_translation_and_permutation(self):
        positions = np.array([.17, .9, 2.37, 3.41, 6.82, 9.95])
        k = np.arange(-31, 32)
        before = point_structure_factor(positions, 10, k)
        after = point_structure_factor((positions+.823)[::-1], 10, k)
        np.testing.assert_allclose(after["S"], before["S"], atol=8e-14, rtol=2e-13)
        np.testing.assert_allclose(after["amplitude"],
            before["amplitude"]*np.exp(-1j*before["Q"]*.823), atol=7e-14)

    def test_cic_partition_and_periodic_seam(self):
        positions = np.array([0, .3, 9.9999, 10.0, -.0001, 22.19])
        counts = cic_assignment(positions, 10, 64)
        self.assertEqual(len(counts), 64)
        self.assertAlmostEqual(np.sum(counts), len(positions), places=14)
        self.assertGreaterEqual(np.min(counts), 0)
        result = cic_structure_factor(positions, 10, [0, 1, -1], 64)
        self.assertAlmostEqual(result["S_raw"][0], len(positions))
        self.assertAlmostEqual(result["S_corrected"][0], len(positions))
        self.assertAlmostEqual(result["mass_residual"], 0, places=14)

    def test_fft_exact_on_grid_and_negative_reciprocal_matching(self):
        m, length = 128, 19.
        positions = np.array([0, 1, 7, 49, 77, 120])*length/m
        k = np.array([-43, -17, 0, 1, 6, 49])
        result = cic_structure_factor(positions, length, k, m)
        np.testing.assert_allclose(result["amplitude_raw"],
                                   result["direct_amplitude"], atol=9e-14)
        # Deconvolution is not exact for a particular discrete assignment: the
        # module exposes this residual instead of treating the window as magic.
        self.assertGreater(np.max(result["normalized_amplitude_error_corrected"]), .01)

    def test_cic_refinement_converges_to_direct_at_fixed_physical_q(self):
        length = 101.
        positions = length*np.mod(np.arange(47)*.6180339887498949+.137, 1)
        k = np.arange(1, 27)
        errors_raw, errors_corrected = [], []
        for m in (512, 1024, 2048, 4096):
            result = cic_structure_factor(positions, length, k, m)
            errors_raw.append(float(np.max(result["normalized_amplitude_error_raw"])))
            errors_corrected.append(float(np.max(result["normalized_amplitude_error_corrected"])))
            np.testing.assert_allclose(result["Q"], 2*np.pi*k/length, atol=0)
        self.assertLess(errors_raw[-1], errors_raw[0]/40)
        self.assertLess(errors_corrected[-1], errors_corrected[0]/40)
        self.assertLess(errors_corrected[-1], 2e-5)

    def test_topological_spectrum_is_fft_of_direct_correlation(self):
        n, j = 127, 7
        i = np.arange(n)
        u = j*i/n+.13*np.sin(2*np.pi*11*i/n)
        result = topological_structure_factor(u, j)
        density = result["density"]-np.mean(result["density"])
        direct_c = np.array([np.mean(density*np.roll(density, -r)) for r in range(n)])
        np.testing.assert_allclose(result["correlation"], direct_c, atol=8e-18)
        np.testing.assert_allclose(result["S"], np.fft.fft(direct_c).real, atol=5e-17)
        self.assertAlmostEqual(result["winding_sum"], j, places=13)
        self.assertLess(result["S"][0], 1e-27)

    def test_topological_uniform_twist_has_no_connected_peak(self):
        n, j = 128, 4
        result = topological_structure_factor(j*np.arange(n)/n, j)
        self.assertEqual(float(np.max(result["S"])), 0)
        self.assertEqual(result["winding_sum"], j)

    def test_soliton_center_train_bragg_and_normalization(self):
        centers = 1.3+17*np.arange(8)
        k = np.arange(25)
        result = soliton_structure_factor(centers, 8*17, k)
        np.testing.assert_allclose(result["S"], np.where(k % 8 == 0, 8, 0),
                                   atol=1e-25, rtol=2e-14)

    def test_api_rejects_mismatched_wavevectors_and_invalid_cells(self):
        for indices in ([.5], [np.nan]):
            with self.assertRaises(ValueError):
                point_structure_factor([0, 1], 2, indices)
        with self.assertRaises(ValueError):
            cic_structure_factor([0, 1], 2, [32], 64)
        with self.assertRaises(ValueError):
            physical_positions([0, 0], -2)
        with self.assertRaises(ValueError):
            topological_structure_factor(np.zeros(16), 0, [9])

    def test_combined_api_keeps_physical_and_index_coordinates_separate(self):
        u = 3*np.arange(64)/64
        result = analyze_static(u, 3, [0, 1, 64], grid_sizes=[1024], centers=[4., 25., 46.])
        self.assertEqual(result["physical_length"], 67)
        self.assertEqual(result["particle_direct"]["particle_count"], 64)
        self.assertEqual(result["soliton_direct"]["particle_count"], 3)
        self.assertEqual(len(result["topological"]["q_index"]), 64)
        self.assertTrue(result["topological"]["connected"])
        self.assertFalse(result["particle_direct"]["connected"])


if __name__ == "__main__":
    unittest.main()
