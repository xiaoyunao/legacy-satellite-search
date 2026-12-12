import unittest
import numpy as np
from scripts.v22_plates import orient
from scripts.v23_catalog import weights
from scripts.v23_physics import histogram
from scripts.v23_modes import ratio
from scripts.v23_trials import crossed,ratios


class Results(unittest.TestCase):
    def test_basin_mass(self):
        w=weights([dict(name='other',mass=x) for x in [.75,.22]])
        self.assertAlmostEqual(w.sum(),1)
        self.assertAlmostEqual(w[0],.75/.97)
        self.assertTrue(np.array_equal(weights([dict(name='DR11-115',mass=x)
                            for x in [.58,.338,.082]]),[0,1,0]))

    def test_invalid_draws(self):
        x=np.array([[0,1,37.5],[1,2,1]])
        counts,no,off=histogram(x,np.arange(3),x<37)
        np.testing.assert_equal(counts,[[1,1],[0,1],[0,1]])
        self.assertEqual((no,off),(1,1))

    def test_marked_foreground(self):
        a=np.array([9.,2.,.01])
        b=np.array([.9,.2,100.])
        take=np.array([True,True,False])
        clean=ratio(a,b,take,.7)
        np.testing.assert_allclose(clean,ratio(a[:2],b[:2],take[:2],.7))
        self.assertGreater(clean[0],ratio(a,b,~np.zeros(3,bool),.7)[0])
        self.assertEqual(ratio(b,b,take,.7)[0],0)

    def test_crossed(self):
        records=[dict(site=s,pop=i,a=i+s,b=2*(i+s)) for i in range(8) for s in range(3)]
        total,rep=crossed(records,['a','b'],'pop')
        np.testing.assert_equal(total,[108,216])
        self.assertTrue(np.all(rep[:,0]*2==rep[:,1]))
        self.assertEqual(ratios(np.array([0]),np.array([0])),[None,None,1])

    def test_east_in_each_panel(self):
        raw=np.arange(64).reshape(4,16)
        out=orient(raw)
        for i in range(4):
            self.assertEqual(out[0,i*4],raw[3,i*4+3])
            self.assertEqual(out[3,i*4+3],raw[0,i*4])
