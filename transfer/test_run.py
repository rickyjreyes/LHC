import unittest
import numpy as np
from run import K, data, gls, fit, basis


class Regression(unittest.TestCase):
    def test_mapping(self):
        m = np.geomspace(.32, 4, 100)
        ref = 2.5
        np.testing.assert_allclose(np.cos(7.025825825825827*np.log(m)+.1889538223),
            np.cos(K*np.log(m*m/ref)+K*np.log(ref)+.1889538223), atol=1e-14)

    def test_archive(self):
        x, s, l, h = data()
        self.assertEqual((len(x), s.sum(), l.sum(), h.sum()), (216,14962,27660,24774))
        d = np.polynomial.chebyshev.chebvander(2*(x-x.min())/np.ptp(x)-1,6)
        n = s+l+h
        t = 2*(fit(s,n,np.column_stack((d,basis(x))))[0]-fit(s,n,d)[0])
        self.assertAlmostEqual(t.item(),1.414778123566066,7)

    def test_algebra_only(self):
        # Dimensionless linear algebra fixture, no experimental interpretation
        x = np.linspace(.2, 6, 12)
        args = (np.column_stack((x-.01,x+.01)),x[:,None],np.ones((12,1)))
        c = np.eye(12)+.2
        y = 1+.1*np.log(x)
        self.assertAlmostEqual(gls(y,*args,c)[1],1)
        t,p,power = gls(y+basis(np.log(x))[:,0],*args,c)
        self.assertGreater(t,0)
        self.assertAlmostEqual(power(0,0),.05)
        self.assertGreater(power(1,0),.05)
        with self.assertRaises(ValueError):
            gls(y,*args,-c)
        with self.assertRaises(ValueError):
            gls(y,args[0][::-1],*args[1:],c)
