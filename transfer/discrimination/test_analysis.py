from simulate import *
import unittest

class Checks(unittest.TestCase):
    def test_original(self):
        for d,t in zip([4,6,8],[.00126151,1.41477812,28.65391972]):
            r=fit(w,w+l+u,design(x,d),H)[0]
            self.assertAlmostEqual(r['T'],t,6)
            self.assertTrue(0<r['loss_range'][0]<r['loss_range'][1]<1)
            np.testing.assert_allclose(np.sum(r['score_parts'],0),r['score'])

    def test_shared(self):
        for tag in ['equal','detector']:
            np.testing.assert_allclose(scenario(tag)[0],scenario('null')[0])

    def test_nested(self):
        for d in [4,6,8]:
            j=models(d,.5)
            self.assertGreater(j['H1']['nll'],j['H3']['nll'])
            self.assertAlmostEqual(j['H1']['nll'],joint(d,.5,'H3',np.zeros(2))['nll'],5)

    def test_direction(self):
        for p in [-3.,0.,2.8]:
            self.assertAlmostEqual(angle(harmonic(.2,p)),p)

    def test_batch(self):
        D=design(x,6)
        ll,b=batchfit(np.array([w,l]),np.array([w+l,l+u]),D)
        for i,(a,n) in enumerate([(w,w+l),(l,l+u)]):
            np.testing.assert_allclose(b[i],run.fit(a,n,D)[1][0],atol=1e-8)

if __name__=='__main__':
    unittest.main()
