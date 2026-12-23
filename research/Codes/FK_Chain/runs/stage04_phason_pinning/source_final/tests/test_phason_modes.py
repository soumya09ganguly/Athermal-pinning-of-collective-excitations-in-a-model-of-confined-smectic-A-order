"""Independent controls for the signed complex Bloch harmonic calculation."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
import phason_modes as pm


class BlochControls(unittest.TestCase):
    def test_free_exact_folded_spectrum(self):
        for n in (2, 3, 7, 16, 31):
            for theta in (0.0, 0.19, 1.2, np.pi, -0.71):
                u = np.linspace(0, 2, n, endpoint=False)
                result = pm.solve_bloch(u, 2, 0, theta, k=n)
                exact = np.sort(4*np.sin((theta+2*np.pi*np.arange(n))/(2*n))**2)
                np.testing.assert_allclose(result["eigenvalues"], exact, atol=4e-15, rtol=4e-15)
                self.assertLess(np.max(result["residuals"]), 8e-15)
                self.assertLess(result["orthogonality_error"], 5e-13)

    def test_locked_exact_substrate_gap(self):
        n, g = 19, .003
        for theta in (0, .73, np.pi):
            result = pm.solve_bloch(np.zeros(n), 0, g, theta, n)
            exact = np.sort(4*np.sin((theta+2*np.pi*np.arange(n))/(2*n))**2+4*np.pi**2*g)
            np.testing.assert_allclose(result["eigenvalues"], exact, atol=4e-15, rtol=4e-15)

    def test_dense_operator_and_banded_independent(self):
        rng = np.random.default_rng(20261025)
        for n in (2, 3, 4, 5, 22):
            u, theta = rng.normal(size=n), .651
            h = pm.dense_bloch(u, 3, .002, theta)
            np.testing.assert_allclose(h, h.conj().T, atol=0)
            v = rng.normal(size=(n, 3))+1j*rng.normal(size=(n, 3))
            np.testing.assert_allclose(h@v, pm.apply_bloch(u, 3, .002, theta, v), atol=2e-15, rtol=2e-15)
            ab, order = pm.banded_bloch(u, 3, .002, theta)
            reconstructed = np.diag(ab[0])
            for band in range(1, len(ab)):
                for b in range(n-band):
                    a = b+band
                    reconstructed[a, b] = ab[band, b]
                    reconstructed[b, a] = np.conj(ab[band, b])
            np.testing.assert_allclose(reconstructed, h[np.ix_(order, order)], atol=0)
            expected = np.linalg.eigvalsh(h)
            np.testing.assert_allclose(pm.solve_bloch(u, 3, .002, theta, n)["eigenvalues"], expected, atol=4e-15, rtol=4e-15)

    def test_explicit_supercell_equals_union_of_bloch_cells(self):
        n, repeats, j, g = 7, 5, 2, .019
        u = np.array([.02, .04, .31, .91, 1.03, 1.37, 1.87])
        repeated = np.concatenate([u+m*j for m in range(repeats)])
        explicit = np.linalg.eigvalsh(pm.dense_bloch(repeated, repeats*j, g, 0))
        folded = np.sort(np.concatenate([
            pm.solve_bloch(u, j, g, 2*np.pi*m/repeats, n)["eigenvalues"]
            for m in range(repeats)]))
        np.testing.assert_allclose(folded, explicit, atol=8e-15, rtol=6e-15)

    def test_boundary_bloch_gauge_matches_plane_wave(self):
        n, theta, band = 17, .82, 4
        q_index = (theta+2*np.pi*band)/n
        wave = np.exp(1j*q_index*np.arange(n))/np.sqrt(n)
        np.testing.assert_allclose(pm.apply_bloch(np.zeros(n), 0, 0, theta, wave),
                                   4*np.sin(q_index/2)**2*wave, atol=3e-15)

    def test_negative_eigenvalue_is_retained(self):
        n, g = 16, .002
        result = pm.solve_bloch(np.full(n, .5), 0, g, 0, 3)
        self.assertLess(result["eigenvalues"][0], 0)
        self.assertAlmostEqual(result["eigenvalues"][0], -4*np.pi**2*g, places=14)

    def test_time_reversal_spectra(self):
        u = np.linspace(.1, 3.1, 25, endpoint=False)
        plus = pm.solve_bloch(u, 3, .01, .94, 9)
        minus = pm.solve_bloch(u, 3, .01, -.94, 9)
        np.testing.assert_allclose(plus["eigenvalues"], minus["eigenvalues"], atol=5e-15)

    def test_phase_character_and_degenerate_subspace_invariance(self):
        n, j = 64, 2
        u = np.arange(n)*j/n+.08*np.sin(2*np.pi*np.arange(n)/n)
        tangent = pm.phase_tangent(u, j)
        np.testing.assert_allclose(np.linalg.norm(tangent), 1)
        diagnostics = pm.mode_character(u, j, tangent[:, None])
        self.assertAlmostEqual(diagnostics["phase_tangent_overlap"][0], 1)
        rng = np.random.default_rng(8)
        basis, _ = np.linalg.qr(np.column_stack([tangent, rng.normal(size=n)]))
        angle = .43
        rotation = np.array([[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]])
        self.assertAlmostEqual(pm.subspace_overlap(tangent, basis), pm.subspace_overlap(tangent, basis@rotation), places=14)

    def test_density_visibility_linear_response(self):
        n = 20
        x = np.arange(n)+.1*np.sin(np.arange(n))
        v = np.cos(2*np.pi*np.arange(n)/n)/np.sqrt(n/2)
        q = np.array([0, .4, 1.1])
        eps = 1e-5
        rho_plus = np.exp(-1j*q[:, None]*(x+eps*v)).sum(axis=1)
        rho_minus = np.exp(-1j*q[:, None]*(x-eps*v)).sum(axis=1)
        direct = np.abs((rho_plus-rho_minus)/(2*eps))**2/n
        actual = pm.density_mode_visibility(x, v, q)[:, 0]
        np.testing.assert_allclose(actual, direct, atol=2e-12, rtol=5e-9)
        self.assertEqual(actual[0], 0)

    def test_participation_uniform_and_localized(self):
        n = 12
        modes = np.column_stack([np.ones(n)/np.sqrt(n), np.eye(n)[:, 0]])
        p = pm.mode_character(np.arange(n)/n, 1, modes)["participation_fraction"]
        np.testing.assert_allclose(p, [1, 1/n], atol=2e-15)

    def test_local_center_translation_has_physical_index_units(self):
        n, j, shift = 128, 2, .032
        u = j*np.arange(n)/n+.14*np.sin(2*np.pi*np.arange(n)/n)
        tangent = pm.phase_tangent(u, j).real
        raw_norm = np.linalg.norm(-j/n-.14*np.sin(2*np.pi/n)*np.cos(2*np.pi*np.arange(n)/n))
        displacement = shift*raw_norm*tangent
        projections = pm.soliton_translation_projections(u, j, displacement, [2, 63, 126], width=8)
        np.testing.assert_allclose(projections[:, 0], shift, atol=2e-15)

    def test_invalid_inputs(self):
        with self.assertRaises(ValueError):
            pm.solve_bloch([0, 0], True, .1, 0)
        with self.assertRaises(ValueError):
            pm.solve_bloch([0, 0], 0, -.1, 0)
        with self.assertRaises(ValueError):
            pm.solve_bloch([0, 0], 0, 0, np.nan)
        with self.assertRaises(ValueError):
            pm.solve_bloch([0, 0], 0, 0, 0, k=True)
        with self.assertRaises(ValueError):
            pm.mode_character([0, 0], 0, np.zeros(2))


if __name__ == "__main__":
    unittest.main(verbosity=2)
