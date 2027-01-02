import unittest
import pyEdgeworthBox as eb
from math import exp as e, sin, sqrt
# python -m unittest discover project_directory '*_test.py'
# cd Dropbox/scripts/edgeworth/pyEdgeworthBox
# python -m unittest testEdgeworthBox

class TestCF(unittest.TestCase):
    #cf=cf1+cf2        EB4=eb.EdgeBox(u2=lambda x,y: x**0.6*y**0.4,u1=lambda x,y: x**0.1*y**0.9,IE2=[10,20],IE1=[20,10])
    def setUp(self):
        self.u1=lambda x: x
        self.u2=lambda x: x
        self.tolerance=0.00001
        self.assertEqual(True,True)

    def pest_(self):
        l1=lambda x: sin(x)/x
        l2=lambda x: 1/x
        self.assertEqual(eb._(l1,0),1)
        self.assertEqual(eb._(l2,0),float("Inf"))

    def testRoot(self):
        f=lambda x: x**2-2*x+1
        self.assertAlmostEqual(eb.root(f,0,10),1)

    def testPrime(self):
        """Test numerical derivative"""
        f=lambda x: x**2
        g=lambda x: sqrt(x)
        self.assertAlmostEqual(eb.prime(f)(1),2,4)
        self.assertAlmostEqual(eb.prime(g)(2),0.5/sqrt(2),4)

    def testSign(self):
        self.assertEqual(eb.sign(5),1)
        self.assertEqual(eb.sign(-5),-1)

    def testMRS(self):
        """Test marginal rate of substitution"""
        u1=lambda x,y: x*y 
        mrs1=eb.MRS(u1)
        self.assertAlmostEqual(mrs1(1,2),2)
        
        uCD1=lambda x,y: (x**0.5)*(y**0.5) # Cobb-Douglas utility
        mrs_uCD1=eb.MRS(uCD1)
        self.assertAlmostEqual(mrs_uCD1(1,2),2,3)
        self.assertAlmostEqual(mrs_uCD1(1,1),1,3)
        
        uCD2=lambda x,y: x**(1/3.0)*y**(2/3.0) # Cobb-Douglas utility
        mrs_uCD2=eb.MRS(uCD2)
        self.assertAlmostEqual(mrs_uCD2(1,2),1,3)
        self.assertAlmostEqual(mrs_uCD2(1,1),0.5,3)

    def testEB(self):
        """Test Cobb-Douglas utility"""
        EB=eb.EdgeBox(u1=lambda x,y: x**0.6*y**0.4,u2=lambda x,y: x**0.1*y**0.9,IE1=[10,20],IE2=[20,10])
        self.assertAlmostEqual(EB.EQ1[0],26.31,2)
        self.assertAlmostEqual(EB.EQ1[1],10.36,2)
    
    def testPriceMRS(self):
        EB=eb.EdgeBox(u1=lambda x,y: x**0.6*y**0.4,u2=lambda x,y: x**0.1*y**0.9,IE1=[10,20],IE2=[20,10])
        x = EB.pMRS1x(EB.EQ1[1], EB.p)
        y = EB.pMRS1y(EB.EQ1[0], EB.p)
        self.assertAlmostEqual(x, EB.EQ1[0])
        self.assertAlmostEqual(y, EB.EQ1[1])

    def testLogEB(self):
        """Test log utility"""
        from math import log
        u = lambda x,y: x*y
        EB = eb.EdgeBox(u1 = u, u2 = u, IE1=[10,20], IE2=[20,10])
        logEB = eb.EdgeBox(u1 = lambda x,y: log(u(x,y)), u2 = lambda x,y: log(u(x,y)), IE1=[10,20], IE2=[20,10])
        self.assertAlmostEqual(EB.EQ1[0], 15, 2)
        self.assertAlmostEqual(EB.EQ1[1], 15, 2)
        self.assertAlmostEqual(logEB.EQ1[0], 15, 2)
        self.assertAlmostEqual(logEB.EQ1[1], 15, 2)

    def testFlip(self):
        """Test the reverse of participants"""
        EB=eb.EdgeBox(u1=lambda x,y: x**0.6*y**0.4,u2=lambda x,y: x**0.1*y**0.9,IE1=[10,20],IE2=[20,10])
        EB_rev=eb.EdgeBox(u2=lambda x,y: x**0.6*y**0.4,u1=lambda x,y: x**0.1*y**0.9,IE2=[10,20],IE1=[20,10])
        self.assertAlmostEqual(EB.EQ2[0], 30 - 26.31, 2)
        self.assertAlmostEqual(EB.EQ2[1], 30 - 10.36, 2)

    def testUIE(self):
        """Test the utility of initial endowment"""
        EB=eb.EdgeBox(u1=lambda x,y: x**0.6*y**0.4,u2=lambda x,y: x**0.1*y**0.9,IE1=[4,10],IE2=[6,10])
        EB_rev=eb.EdgeBox(u2=lambda x,y: x**0.6*y**0.4,u1=lambda x,y: x**0.1*y**0.9,IE2=[4,10],IE1=[6,10])
        self.assertAlmostEqual(EB.UIE1, 5.770799623628854)
        self.assertAlmostEqual(EB_rev.UIE2, 5.770799623628854)

    def testCore(self):
        """Every grid point between PU1 and PU2 is in the core and lies on the Pareto curve"""
        u = lambda x,y: x*y
        EB = eb.EdgeBox(u1 = u, u2 = u, IE1=[10,20], IE2=[20,10])
        expected_X = [x for x in EB.X if EB.PU1[0] <= x <= EB.PU2[0]]
        self.assertGreater(len(expected_X), 1)
        self.assertEqual([x for x, _ in EB.CORE], expected_X)
        for x, y in EB.CORE:
            self.assertAlmostEqual(y, x, 3) # symmetric utilities in a square box: Pareto set is the diagonal

    def testKinkedIndifferenceCurve(self):
        """Issue #6: the indifference curve of max(x,y) through (1,2) is an L with a vertical part: y=2 for x<=2, x=2 for y<=2"""
        import numpy as np
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        EB = eb.EdgeBox(u1=lambda x,y: max(x,y), u2=lambda x,y: x+y, IE1=[1,2], IE2=[2,1])
        contour, _ = EB._plot_indifference_curve(EB._utility_grid(EB.u1), EB.UIE1, color="blue")
        plt.close('all')
        vertices = np.concatenate([path.vertices for path in contour.get_paths()])
        vertical = vertices[np.isclose(vertices[:,0], 2, atol=0.02)]
        self.assertGreater(vertical[:,1].max() - vertical[:,1].min(), 1.9) # vertical part, from y=0 up to y=2
        horizontal = vertices[np.isclose(vertices[:,1], 2, atol=0.02)]
        self.assertGreater(horizontal[:,0].max() - horizontal[:,0].min(), 1.9) # horizontal part, from x=0 up to x=2

    def testPlot(self):
        """plot() runs and saves a file, also for non-differentiable utilities (issue #6)"""
        import os, tempfile
        import numpy as np
        import matplotlib
        matplotlib.use('Agg')
        cases = [
            eb.EdgeBox(u1=lambda x,y: x**0.6*y**0.4, u2=lambda x,y: x**0.1*y**0.9, IE1=[10,20], IE2=[20,10]),
            eb.EdgeBox(u1=lambda x,y: np.maximum(x,y), u2=lambda x,y: x+y, IE1=[1,2], IE2=[2,1]),
            eb.EdgeBox(u1=lambda x,y: np.minimum(x,y), u2=lambda x,y: x+y, IE1=[1,2], IE2=[2,1]),
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            for i, EB in enumerate(cases):
                fname = os.path.join(tmpdir, f'eb_{i}.png')
                EB.plot(fname=fname)
                self.assertGreater(os.path.getsize(fname), 0)
        
        

class TestRegressions(unittest.TestCase):
    def setUp(self):
        self.u = lambda x, y: x**0.5 * y**0.5

    def testCornerEndowment(self):
        EB = eb.EdgeBox(self.u, self.u, [10, 0], [0, 10])
        self.assertAlmostEqual(EB.EQ1[0], 5, 2)
        self.assertAlmostEqual(EB.EQ1[1], 5, 2)

    def testSmallEndowment(self):
        EB = eb.EdgeBox(self.u, self.u, [.01, .02], [.02, .01])
        self.assertAlmostEqual(EB.EQ1[0], .015, 4)
        self.assertAlmostEqual(EB.EQ1[1], .015, 4)

    def testComplementNonSquareBox(self):
        EB = eb.EdgeBox(self.u, self.u, [5, 10], [15, 30])
        self.assertAlmostEqual(EB.pMRS2y_compl(10, 2), 20, 3)


class TestLinear(unittest.TestCase):
    """perfect substitutes (constant MRS), incl. utilities of a single good (issue #9)"""

    def assertBundle(self, bundle, expected, places=3):
        self.assertAlmostEqual(bundle[0], expected[0], places)
        self.assertAlmostEqual(bundle[1], expected[1], places)

    def testConstantMRS(self):
        from math import log
        import numpy as np
        W = [3, 3]
        self.assertAlmostEqual(eb.constant_MRS(lambda x,y: x + 2*y, W), 0.5)
        self.assertAlmostEqual(eb.constant_MRS(lambda x,y: log(x + 2*y), W), 0.5) # MRS doesn't change with monotone transformations
        self.assertAlmostEqual(eb.constant_MRS(lambda x,y: (3*x + y)**2, [.03, .03]), 3) # tiny box
        self.assertEqual(eb.constant_MRS(lambda x,y: y, W), 0)
        self.assertEqual(eb.constant_MRS(lambda x,y: sqrt(x), W), float('inf'))
        for u in [lambda x,y: x*y, lambda x,y: x**0.99*y**0.01, lambda x,y: np.minimum(x, y), lambda x,y: x + log(y),
                  lambda x,y: x + y + max(0, x - 0.95*W[0]), # kink close to the edge of the box
                  lambda x,y: 1]: # constant
            self.assertIsNone(eb.constant_MRS(u, W))

    def testBothLinear(self):
        # MRS1 = 0.5 < MRS2 = 2: the 1st participant sells x, p = w2y/w1x = 1 is between the MRS, corner (0, 3)
        EB = eb.EdgeBox(u1=lambda x,y: x + 2*y, u2=lambda x,y: 2*x + y, IE1=[1,2], IE2=[2,1])
        self.assertBundle(EB.EQ1, [0, 3])
        self.assertAlmostEqual(EB.p, 1)
        # Pareto set: the left and the top edge; core: u1 = x + 2y >= 5 and u2 = 2(3-x) + (3-y) >= 5 on them
        self.assertTrue(all(x == 0 or y == 3 for x, y in EB.PARETO))
        self.assertTrue(all((x == 0 and 2.5 <= y <= 3) or (y == 3 and 0 <= x <= 0.5) for x, y in EB.CORE))
        # mirrored
        EB = eb.EdgeBox(u1=lambda x,y: 2*x + y, u2=lambda x,y: x + 2*y, IE1=[1,2], IE2=[2,1])
        self.assertBundle(EB.EQ1, [3, 0])
        self.assertTrue(all(x == 3 or y == 0 for x, y in EB.PARETO))
        # price clamped to an MRS: w1y/w2x = 4 > MRS1 = 2, so p = 2 and the 1st participant gets all x and keeps some y
        EB = eb.EdgeBox(u1=lambda x,y: 2*x + y, u2=lambda x,y: x + 2*y, IE1=[1,4], IE2=[1,1])
        self.assertAlmostEqual(EB.p, 2)
        self.assertBundle(EB.EQ1, [2, 2])

    def testSameMRS(self):
        EB = eb.EdgeBox(u1=lambda x,y: x + y, u2=lambda x,y: 2*x + 2*y, IE1=[1,2], IE2=[2,1])
        self.assertBundle(EB.EQ1, [1, 2]) # no trade
        self.assertAlmostEqual(EB.p, 1)
        self.assertTrue(all(abs(x + y - 3) < 1e-9 for x, y in EB.CORE)) # the common indifference line
        from math import log
        EB = eb.EdgeBox(u1=lambda x,y: log(x + y), u2=lambda x,y: x + y, IE1=[1,2], IE2=[2,1]) # a transformation
        self.assertBundle(EB.EQ1, [1, 2])
        self.assertEqual(EB.PARETO, [])

    def testOneLinear(self):
        u_lin, u_cd = lambda x,y: x + y, lambda x,y: x*y
        # interior: p = MRS1 = 1, the 2nd participant demands (15, 15) with wealth 30, the 1st gets the rest
        EB = eb.EdgeBox(u1=u_lin, u2=u_cd, IE1=[15,5], IE2=[5,25])
        self.assertBundle(EB.EQ1, [5, 15])
        self.assertAlmostEqual(EB.p, 1, 4)
        self.assertTrue(all(abs(y - 10 - x) < 1e-6 for x, y in EB.CORE)) # on the curve where MRS2 = 1
        # no trade
        EB = eb.EdgeBox(u1=u_lin, u2=u_cd, IE1=[10,10], IE2=[10,10])
        self.assertBundle(EB.EQ1, [10, 10])
        # corner: at p = MRS1 = 0.5 the 2nd participant would demand more x than there is, so the 1st sells all her x:
        # 2nd demands x = (19p + 19)/(2p) = 20, i.e. p = 19/21
        EB = eb.EdgeBox(u1=lambda x,y: x + 2*y, u2=u_cd, IE1=[1,1], IE2=[19,19])
        self.assertAlmostEqual(EB.p, 19/21, 4)
        self.assertBundle(EB.EQ1, [0, 1 + 19/21])
        # the 2nd participant is linear
        EB = eb.EdgeBox(u1=u_cd, u2=u_lin, IE1=[5,25], IE2=[15,5])
        self.assertBundle(EB.EQ1, [15, 15])

    def testSingleGood(self):
        """issue #9"""
        EB = eb.EdgeBox(u1=lambda x,y: y, u2=lambda x,y: x, IE1=[1,1], IE2=[1,1])
        self.assertBundle(EB.EQ1, [0, 2])
        self.assertAlmostEqual(EB.p, 1)
        self.assertEqual(EB.PARETO, [(0, 2)])
        # the 1st participant sells all x: (p + 1)/(2p) = 2 for the 2nd participant's demand of x, p = 1/3
        EB = eb.EdgeBox(u1=lambda x,y: y, u2=lambda x,y: x*y, IE1=[1,1], IE2=[1,1])
        self.assertBundle(EB.EQ1, [0, 4/3])
        self.assertAlmostEqual(EB.p, 1/3, 4)
        self.assertTrue(all(x == 0 for x, y in EB.PARETO))
        self.assertTrue(all(x == 0 and 1 <= y <= 1.5 for x, y in EB.CORE))
        EB = eb.EdgeBox(u1=lambda x,y: y, u2=lambda x,y: y, IE1=[1,2], IE2=[3,4])
        self.assertBundle(EB.EQ1, [1, 2])
        self.assertEqual(EB.p, 0)

    def testKinkedVsLinear(self):
        import numpy as np
        # the kinks of min(x,y) are efficient (the 1st participant doesn't need more of either good alone),
        # those of max(x,y) aren't
        EB = eb.EdgeBox(u1=lambda x,y: np.minimum(x,y), u2=lambda x,y: x + y, IE1=[1,2], IE2=[2,1])
        self.assertBundle(EB.EQ1, [1.5, 1.5])
        interior = [(x, y) for x, y in EB.PARETO if 0 < x < 3 and 0 < y < 3]
        self.assertGreater(len(interior), 90)
        self.assertTrue(all(abs(x - y) < 1e-6 for x, y in interior))
        EB = eb.EdgeBox(u1=lambda x,y: np.maximum(x,y), u2=lambda x,y: x + y, IE1=[1,2], IE2=[2,1])
        self.assertTrue(all(x in (0, 3) or y in (0, 3) for x, y in EB.PARETO))

def main():
    unittest.main()

if __name__=='__main__':
    main()
