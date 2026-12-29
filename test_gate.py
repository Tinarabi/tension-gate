import unittest
import numpy as np
from gate import UNIT, KBT, prob, fit, observe, nll, AREA, ENERGY


class Recovery(unittest.TestCase):
    def test_scales(self):
        self.assertAlmostEqual((1e-3*1e-18)/UNIT,1)
        self.assertAlmostEqual(prob(10),.5,delta=1e-12)
        self.assertTrue(np.all(np.diff(prob(np.arange(20)))>0))
        np.testing.assert_array_equal(prob([0,1e6],AREA,1000),[0,1])

    def test_invalid(self):
        for k in ([1,-1],[1,.5],[3,2],[0,np.nan],[0]):
            with self.assertRaises(ValueError):
                fit([1,2],k,[2,2])

    def test_undefined(self):
        for k in ([0,0],[2,2],[0,2],[0,1],[1,1],[2,0]):
            with self.assertRaises(ValueError):
                fit([1,2],k,[2,2])
        with self.assertRaises(ValueError):
            fit([1,1],[1,0],[2,2])

    def test_exact(self):
        # log odds at two tensions are ±log(4).
        f = fit([9,11],[20,80],[100,100])
        self.assertAlmostEqual(f['area'],np.log(4)*KBT/UNIT,places=9)
        self.assertAlmostEqual(f['energy'],10*np.log(4),places=9)
        self.assertLess(f['low'],f['area'])
        self.assertGreater(f['high'],f['area'])
        g = fit([9,9,11],[8,12,80],[50,50,100])
        self.assertAlmostEqual(f['area'],g['area'])

    def test_grid(self):
        x,k,n=observe('span',98)
        f=fit(x,k,n)
        best=min((nll(x,k,n,a,g),a,g) for a in np.linspace(5,11,121)
                 for g in np.linspace(10,30,401))
        self.assertLessEqual(f['loss'],best[0]+1e-10)
        self.assertAlmostEqual(f['area'],best[1],delta=.05)

    def test_profile(self):
        x=np.array([9.,11.])
        n=np.array([100,100])
        k=np.array([20,80])
        f=fit(x,k,n)
        for a in (f['low'],f['high']):
            # Equal counts by reflection pin the midpoint at 10.
            g=a*10*UNIT/KBT
            self.assertAlmostEqual(2*(nll(x,k,n,a,g)-f['loss']),3.84145882,places=7)

    def test_seed(self):
        with self.assertRaisesRegex(ValueError,'separation'):
            fit(*observe('below',98))
