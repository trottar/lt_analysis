"""Analytic covariance and physical angular-direction extraction witnesses."""
import sys
from pathlib import Path
import unittest
import numpy as np
sys.path[:0]=[str(Path(__file__).resolve().parents[1]/"src/cuts")]
from joint_d_statistics import (fit_lt_covariance,transform_cross_section,
    combine_strata,StatisticsUnavailable)

class CovarianceTests(unittest.TestCase):
    @staticmethod
    def inputs():
        phi=np.tile(np.arange(-160.,181.,40.),2)
        eps=np.repeat([.4805,.7148],9)
        x=np.deg2rad(phi)
        design=np.column_stack((np.ones(18),eps,np.sqrt(2*eps*(1+eps))*np.cos(x),eps*np.cos(2*x)))
        truth=np.array([5.,10.,-.7,.4])
        cov=np.eye(18)*.03+.01*np.ones((18,18))
        return phi,eps,design,truth,cov
    def test_full_covariance_existing_traditional_parameterization(self):
        phi,eps,a,p,c=self.inputs()
        fit=fit_lt_covariance(phi,eps,a@p,c)
        np.testing.assert_allclose(fit["coefficients"],p,atol=2e-9,rtol=2e-9)
        np.testing.assert_allclose(fit["covariance"],np.linalg.inv(a.T@np.linalg.solve(c,a)),rtol=2e-6,atol=1e-8)
        self.assertEqual(fit["ndof"],14)
        # Positive and negative angular interference are directional witnesses.
        self.assertLess((a@p)[4],(a@p)[0])
    def test_cauchy_coefficient_covariance_transform(self):
        phi,eps,a,p,c=self.inputs()
        fit=fit_lt_covariance(phi,eps,a@p,c,mode="cauchy",initial=[5.,10.,-.1,.05])
        np.testing.assert_allclose(fit["coefficients"],p,atol=2e-8,rtol=2e-8)
        np.testing.assert_allclose(fit["covariance"],np.linalg.inv(a.T@np.linalg.solve(c,a)),rtol=2e-6,atol=1e-8)
    def test_singular_and_unsupported_bound_stops(self):
        phi,eps,a,p,c=self.inputs()
        with self.assertRaisesRegex(StatisticsUnavailable,"singular"):
            fit_lt_covariance(phi,eps,a@p,np.ones((18,18)))
        with self.assertRaises(StatisticsUnavailable):
            fit_lt_covariance(phi,np.zeros(18),a@p,c)
    def test_unseparated_factor_covariance_and_signed_values(self):
        ratio=np.array([-.5,1.25]);c=np.array([[2.,-.3],[-.3,1.]])
        x,cx=transform_cross_section(ratio,c,[3.,7.])
        np.testing.assert_array_equal(x,[-1.5,8.75])
        np.testing.assert_allclose(cx,[[18.,-6.3],[-6.3,49.]])
    def test_sum_before_ratio_same_contributors_and_shared_denominator(self):
        def stratum(name,data,simc,draws):
            return dict(stratum_id=name,keys=["phi0"],data=[data],simc=[simc],
                retained=[True],valid=[True],data_draws=np.array(draws)[:,0,None],simc_draws=np.array(draws)[:,1,None])
        a=stratum("a",2.,1.,[[1.,.5],[2.,1.],[3.,1.5]])
        b=stratum("b",3.,3.,[[2.,3.],[3.,3.],[4.,3.]])
        result=combine_strata([a,b])
        self.assertEqual(result["ratio"][0],1.25)
        self.assertEqual(result["contributors"],[["a","b"]])
        self.assertNotEqual(result["ratio"][0],(2.+1.)/2.)
        expected=np.array([(x[0]+y[0])/(x[1]+y[1]) for x in [[1.,.5],[2.,1.],[3.,1.5]]
                           for y in [[2.,3.],[3.,3.],[4.,3.]]])
        self.assertEqual(result["common_count"],9)
        np.testing.assert_allclose(result["covariance"],[ [np.var(expected,ddof=1)] ])
        b["keys"]=["different"]
        with self.assertRaises(StatisticsUnavailable): combine_strata([a,b])

if __name__=="__main__": unittest.main(verbosity=2)
