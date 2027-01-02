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

class TestSingleGood(unittest.TestCase):
    def testMRSSingleGood(self):
        self.assertEqual(eb.MRS(lambda x, y: y)(1, 2), 0.0)
        self.assertEqual(eb.MRS(lambda x, y: x)(1, 2), float('inf'))

    def testScenarioA_YvsX(self):
        EB = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[1, 1], IE2=[1, 1])
        self.assertAlmostEqual(EB.EQ1[0], 0.0, 5)
        self.assertAlmostEqual(EB.EQ1[1], 2.0, 5)
        self.assertAlmostEqual(EB.EQ2[0], 2.0, 5)
        self.assertAlmostEqual(EB.EQ2[1], 0.0, 5)
        self.assertAlmostEqual(EB.p, 1.0, 5)
        self.assertEqual(EB.PARETO, [(0.0, 2.0)])
        self.assertEqual(EB.CORE, [(0.0, 2.0)])
        self.assertTrue(all(y == 1 for _, y in EB.U1))
        self.assertTrue(all(x == 1 for x, _ in EB.U2))
        self.assertTrue(all(y == 2.0 for _, y in EB.U1_EQ))
        self.assertTrue(all(x == 0.0 for x, _ in EB.U2_EQ))
        self.assertAlmostEqual(EB.Bp(EB.EQ1[0]), EB.EQ1[1], 5)

    def testScenarioA_AsymmetricAndReversed(self):
        EB1 = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[2, 1], IE2=[3, 4])
        self.assertAlmostEqual(EB1.EQ1[0], 0.0, 5)
        self.assertAlmostEqual(EB1.EQ1[1], 5.0, 5)
        self.assertAlmostEqual(EB1.p, 2.0, 5)

        EB2 = eb.EdgeBox(u1=lambda x, y: x, u2=lambda x, y: y, IE1=[2, 3], IE2=[4, 1])
        self.assertAlmostEqual(EB2.EQ1[0], 6.0, 5)
        self.assertAlmostEqual(EB2.EQ1[1], 0.0, 5)
        self.assertAlmostEqual(EB2.p, 0.75, 5)

    def testScenarioA_MonotonicTransforms(self):
        from math import log
        EB_pow = eb.EdgeBox(u1=lambda x, y: y**2, u2=lambda x, y: sqrt(x), IE1=[2, 1], IE2=[3, 4])
        self.assertAlmostEqual(EB_pow.EQ1[0], 0.0, 5)
        self.assertAlmostEqual(EB_pow.EQ1[1], 5.0, 5)
        self.assertAlmostEqual(EB_pow.p, 2.0, 5)

        EB_log = eb.EdgeBox(u1=lambda x, y: log(y + 1), u2=lambda x, y: x**2, IE1=[2, 1], IE2=[3, 4])
        self.assertAlmostEqual(EB_log.EQ1[0], 0.0, 5)
        self.assertAlmostEqual(EB_log.EQ1[1], 5.0, 5)
        self.assertAlmostEqual(EB_log.p, 2.0, 5)

    def testScenarioA_CornerEndowments(self):
        # Already at optimal corner
        EB_opt = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[0, 2], IE2=[2, 0])
        self.assertEqual(EB_opt.EQ1, [0.0, 2.0])
        self.assertTrue(EB_opt.p > 0)

        # w1x = 0, w2y > 0 -> p = inf, vertical budget line at x = 0
        EB_inf = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[0, 1], IE2=[2, 1])
        self.assertEqual(EB_inf.EQ1, [0.0, 2.0])
        self.assertEqual(EB_inf.p, float('inf'))
        self.assertEqual(EB_inf.p_weighted, [1.0, 0.0])
        self.assertTrue(all(x == 0 for x, _ in EB_inf.BUDGET))

        # w1x > 0, w2y = 0 -> p = 0, horizontal budget line at y = 2
        EB_zero = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[1, 2], IE2=[1, 0])
        self.assertEqual(EB_zero.EQ1, [0.0, 2.0])
        self.assertEqual(EB_zero.p, 0.0)
        self.assertEqual(EB_zero.p_weighted, [0.0, 1.0])
        self.assertTrue(all(y == 2.0 for _, y in EB_zero.BUDGET))

    def testScenarioB_OneSingleOneBoth(self):
        # B1: u1=y, u2=x*y -> left edge Pareto, EQ1=(0, 4/3), p=1/3
        EB1 = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x * y, IE1=[1, 1], IE2=[1, 1])
        self.assertAlmostEqual(EB1.EQ1[0], 0.0, 4)
        self.assertAlmostEqual(EB1.EQ1[1], 4.0 / 3.0, 3)
        self.assertAlmostEqual(EB1.EQ2[0], 2.0, 4)
        self.assertAlmostEqual(EB1.EQ2[1], 2.0 / 3.0, 3)
        self.assertAlmostEqual(EB1.p, 1.0 / 3.0, 3)
        self.assertTrue(all(x == 0.0 for x, _ in EB1.PARETO))
        self.assertTrue(all(x == 0.0 and 1.0 <= y <= 1.5 for x, y in EB1.CORE))

        # B2: u1=x, u2=x*y -> bottom edge Pareto, EQ1=(4/3, 0), p=3
        EB2 = eb.EdgeBox(u1=lambda x, y: x, u2=lambda x, y: x * y, IE1=[1, 1], IE2=[1, 1])
        self.assertAlmostEqual(EB2.EQ1[0], 4.0 / 3.0, 3)
        self.assertAlmostEqual(EB2.EQ1[1], 0.0, 4)
        self.assertAlmostEqual(EB2.p, 3.0, 3)
        self.assertTrue(all(y == 0.0 for _, y in EB2.PARETO))
        self.assertTrue(all(y == 0.0 and 1.0 <= x <= 1.5 for x, y in EB2.CORE))

        # B3: u1=x*y, u2=y -> right edge Pareto, EQ1=(2, 2/3), p=1/3
        EB3 = eb.EdgeBox(u1=lambda x, y: x * y, u2=lambda x, y: y, IE1=[1, 1], IE2=[1, 1])
        self.assertAlmostEqual(EB3.EQ1[0], 2.0, 4)
        self.assertAlmostEqual(EB3.EQ1[1], 2.0 / 3.0, 3)
        self.assertAlmostEqual(EB3.p, 1.0 / 3.0, 3)
        self.assertTrue(all(x == 2.0 for x, _ in EB3.PARETO))
        self.assertTrue(all(x == 2.0 and 0.5 <= y <= 1.0 for x, y in EB3.CORE))

        # B4: u1=sqrt(x*y), u2=x -> top edge Pareto, EQ1=(2/3, 2), p=3
        EB4 = eb.EdgeBox(u1=lambda x, y: x**0.5 * y**0.5, u2=lambda x, y: x, IE1=[1, 1], IE2=[1, 1])
        self.assertAlmostEqual(EB4.EQ1[0], 2.0 / 3.0, 3)
        self.assertAlmostEqual(EB4.EQ1[1], 2.0, 4)
        self.assertAlmostEqual(EB4.p, 3.0, 3)
        self.assertTrue(all(y == 2.0 for _, y in EB4.PARETO))
        self.assertTrue(all(y == 2.0 and 0.5 <= x <= 1.0 for x, y in EB4.CORE))

        # Boundary endowment: player 1 already has no x
        EB_edge = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x * y, IE1=[0, 1], IE2=[2, 1])
        self.assertAlmostEqual(EB_edge.EQ1[0], 0.0, 4)
        self.assertAlmostEqual(EB_edge.EQ1[1], 1.0, 4)
        self.assertAlmostEqual(EB_edge.p, 0.5, 3)

        # Corner endowment with domain-restricted utility (avoids evaluating negative coords in prime)
        EB_corner = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: sqrt(x) * sqrt(y), IE1=[0, 2], IE2=[2, 0])
        self.assertAlmostEqual(EB_corner.EQ1[0], 0.0, 4)
        self.assertAlmostEqual(EB_corner.EQ1[1], 2.0, 4)
        self.assertEqual(EB_corner.p, 0.0)

    def testScenarioC_SameSingleGood(self):
        EB_y = eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: y, IE1=[1, 2], IE2=[3, 4])
        self.assertEqual(EB_y.EQ1, [1.0, 2.0])
        self.assertEqual(EB_y.p, 0.0)
        self.assertTrue(all(y == 2 for _, y in EB_y.CORE))

        EB_x = eb.EdgeBox(u1=lambda x, y: x, u2=lambda x, y: x, IE1=[1, 2], IE2=[3, 4])
        self.assertEqual(EB_x.EQ1, [1.0, 2.0])
        self.assertEqual(EB_x.p, float('inf'))
        self.assertEqual(EB_x.p_weighted, [1.0, 0.0])
        self.assertTrue(all(x == 1 for x, _ in EB_x.CORE))
        self.assertTrue(all(x == 1 for x, _ in EB_x.BUDGET))

    def testPlotSingleGood(self):
        import os
        import tempfile
        import matplotlib
        matplotlib.use('Agg')

        cases = [
            eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[1, 1], IE2=[1, 1]),
            eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[0, 1], IE2=[2, 1]),
            eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x, IE1=[1, 2], IE2=[1, 0]),
            eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: x * y, IE1=[1, 1], IE2=[1, 1]),
            eb.EdgeBox(u1=lambda x, y: x, u2=lambda x, y: x * y, IE1=[1, 1], IE2=[1, 1]),
            eb.EdgeBox(u1=lambda x, y: y, u2=lambda x, y: y, IE1=[1, 2], IE2=[3, 4]),
            eb.EdgeBox(u1=lambda x, y: x, u2=lambda x, y: x, IE1=[1, 2], IE2=[3, 4]),
        ]
        with tempfile.TemporaryDirectory() as tmpdir:
            for idx, EB in enumerate(cases):
                out_path = os.path.join(tmpdir, f'eb_{idx}.png')
                EB.plot(fname=out_path)
                self.assertTrue(os.path.exists(out_path))
                self.assertGreater(os.path.getsize(out_path), 0)

def main():
    unittest.main()

if __name__=='__main__':
    main()
