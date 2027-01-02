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

def main():
    unittest.main()

if __name__=='__main__':
    main()
