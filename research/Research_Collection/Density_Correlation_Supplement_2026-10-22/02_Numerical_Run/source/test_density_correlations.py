import sys
from pathlib import Path
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'analysis'))
from stage03_density_correlations import (topological_density,center_density,correlation,
    fractional_correlation,decay_gate,validate_correlation,DEFAULT_CONFIG)


class DensityControls(unittest.TestCase):
    def test_twisted_uniform_density_is_constant(self):
        u=np.arange(128,dtype=float)*3/128
        rho=topological_density(u,3)
        np.testing.assert_allclose(rho,3/128,atol=0,rtol=0)
        np.testing.assert_array_equal(correlation(rho)[0],np.zeros(128))

    def test_analytic_sinusoidal_covariance(self):
        n=512; r=np.arange(n);phase=2*np.pi*((7*r)%n)/n
        rho=2+.3*np.cos(phase)
        c,p=correlation(rho)
        np.testing.assert_allclose(c,.045*np.cos(phase),atol=2e-16,rtol=0)
        self.assertAlmostEqual(float(np.sum(p)),.045,places=14)

    def test_fractional_lag_not_integer_rounding(self):
        n=512;k=7;i=np.arange(n);rho=np.cos(2*np.pi*k*i/n)
        c,p=correlation(rho);lags=np.arange(1,4)*n/k
        np.testing.assert_allclose(fractional_correlation(p,lags),.5,atol=1e-15)
        self.assertLess(c[round(n/k)],.5)

    def test_canonical_sum_rule_disables_zero_mode_estimator(self):
        rho=np.r_[1.,np.zeros(255)]
        c,p=correlation(rho)
        self.assertEqual(p[0],0)
        self.assertAlmostEqual(float(np.sum(c)),0,places=16)
        self.assertLess(float(p[0]/p[1]-1),0)

    def test_kernel_mass_and_integer_translation(self):
        centers=[.123,41.7,104.8]
        rho=center_density(128,centers,8)
        translated=center_density(128,np.asarray(centers)+7,8)
        self.assertAlmostEqual(float(np.sum(rho)),3,places=14)
        np.testing.assert_allclose(translated,np.roll(rho,7),atol=2e-16,rtol=0)

    def test_periodic_train_never_becomes_a_decay_length(self):
        rho=center_density(1024,np.arange(16)*64+.333,8)
        c,p=correlation(rho);gate,peaks=decay_gate(c,p,16)
        self.assertEqual(gate['decay_status'],'no_resolved_decay')
        self.assertIsNone(gate['candidate_decay_length'])
        np.testing.assert_allclose([r['amplitude'] for r in peaks],1,atol=2e-15)

    def test_no_length_from_few_isolated_pulses(self):
        rho=center_density(512,[256.5],8)
        c,p=correlation(rho);gate,_=decay_gate(c,p,1)
        self.assertEqual(gate['decay_status'],'too_few_recurrences')
        self.assertIsNone(gate['candidate_decay_length'])

    def test_empty_density_has_no_normalized_correlation(self):
        c,p=correlation(np.zeros(128));gate,_=decay_gate(c,p,0)
        self.assertEqual(gate['decay_status'],'zero_variance')
        self.assertIsNone(gate['first_recurrence'])

    def test_positive_decay_control_is_identified(self):
        n=4096;r=np.arange(n);ell=400;k=64
        target=(np.exp(-r/ell)+np.exp(-(n-r)/ell))/(1+np.exp(-n/ell))*np.cos(2*np.pi*k*r/n)
        target-=np.mean(target)
        p=np.fft.fft(target).real/n
        self.assertGreater(float(np.min(p)),-1e-13)
        rho=np.fft.ifft(n*np.sqrt(np.maximum(p,0))).real
        c,p=correlation(rho);gate,_=decay_gate(c,p,k)
        self.assertEqual(gate['decay_status'],'candidate_decay_requires_cross_checks')
        self.assertLess(abs(gate['candidate_decay_length']/ell-1),.02)

    def test_gaussian_self_peak_width_follows_kernel(self):
        widths=[]
        for sigma in (4,8,16):
            c,_=correlation(center_density(1024,[512.5],sigma))
            # Remove exactly known mean-density subtraction from a single pulse.
            positive=c+1/1024**2
            widths.append(np.sqrt(-9/(2*np.log(positive[3]/positive[0]))))
        np.testing.assert_allclose(widths,np.sqrt(2)*np.array([4,8,16]),rtol=2e-8)

    def test_nearly_uniform_smoothing_uses_absolute_mean_roundoff(self):
        rho=center_density(512,np.arange(32)*16+.333,16)
        c,p=correlation(rho); checks=[]
        validate_correlation(rho,c,p,checks,'near_uniform')
        self.assertTrue(all(row['passed'] for row in checks),checks)
        zero=next(row for row in checks if row['name'].endswith('zero_mode_mean_absolute'))
        self.assertLessEqual(zero['value'],zero['tolerance'])


if __name__=='__main__':unittest.main()
