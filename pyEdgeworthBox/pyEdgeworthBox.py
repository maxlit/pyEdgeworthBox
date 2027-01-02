import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from math import copysign, atan, atan2, tan, pi, log, exp
from scipy.optimize import brenth
from scipy.optimize import fmin_l_bfgs_b,fmin_cg,fminbound


"""
sign of the number
"""
def sign(x):
    if x==0:
        return 0
    else:
        return copysign(1,x)

"""
if function f can't be computed, return None
"""
def f_None(f,x):
    try:
        return f(x)
    except:
        return None

"""
if the bound was touched returns None

L is the level of the function f
"""
def correct(x,y,f,L):
    eps=10e-5
    if abs(f(x,y)-L)>eps:
        return None
    else:
        return y

"""
if output can't be produced, return 0, if there's division by zero, then it looks for the limit and returns it
"""
def _(f,*x):
    try:
        out=f(*x)
        if out is None:
            return float("inf")
        else:
            return out
    except ZeroDivisionError:
        l = len(x)
        eps = abs(f(*[1e-02]*l) - f(*[1e-04]*l))
        # if converges
        if abs(f(*[1e-04]*l) - f(*[1e-06]*l)) < eps and abs(f(*[1e-06]*l)-f(*[1e-08 ]*l)) < eps:
            return f(*[1e-10]*l)
        else:
            return sign(f(*[1e-10]*l)) * float("inf")

"""
produces the array of the first items of the element of the array
"""
def fst(X):
    return list(map(lambda x: x[0],X))
"""
produces the array of the second items of the element of the array
"""
def snd(X):
    return list(map(lambda x: x[1],X))

"""
unpacks [(X_1,Y_1),...,(X_k,Y_k),...,(X_n,Y_n)] into [(X_1,...,X_k,...,X_n),(Y_1,...,Y_k,...,Y_n)]
"""
def unpack(X):
    return [fst(X),snd(X)]

"""
inserts (nan, nan) between consecutive points that are farther apart than max_step, so that a plot doesn't connect them
"""
def break_gaps(points, max_step):
    out = []
    for i, point in enumerate(points):
        if i > 0 and np.hypot(point[0] - points[i-1][0], point[1] - points[i-1][1]) > max_step:
            out.append((np.nan, np.nan))
        out.append(point)
    return out

"""
find the root of the function. If the ends of the interval have the same signs, try to make it smaller
"""
def rootalt(f,a,b):
    eps=(b-a)/64.0
    turn=0
    N_iter=10
    while abs(a-b)>eps and N_iter > 0:
        N_iter-=1
        try:
            #return fmin_cg(f,(a+b)/2.0)[0]
            return brenth(f,a,b)
        except ValueError:
            if turn==0:
                a=a+eps
                turn=1
            else:
                b=b+eps
                turn=0
    #return root2(f,a,b)
    return None

def root(f,a,b):
    a_init=a
    b_init=b
    eps=(b-a)/16.0
    turn=0
    N_iter=12
    while abs(a-b)>eps and N_iter > 0 and f(a)*f(b)>0:
        N_iter-=1
        if turn==0:
            a=a+eps
            turn=1
        else:
            b=b-eps
            turn=0
    try:
        return brenth(f,a,b)
    except ValueError:
        return fminbound(f,a_init,b_init)

    
     

def root2(f,a,b):
    return fmin_cg(f,(a+b)/2.0,disp=False)[0]

def root3(f,a,b):
    return fmin_l_bfgs_b(func=f,x0=(a+b)/2,bounds=[a,b])

"""
2-point numerical derivative
"""
def prime(f,dt=10e-3):
    def derivative(x):
        # only near zero: halve x, so that x-h never leaves the domain of f
        h = dt if x == 0 or abs(x) > 2*dt else abs(x)*1e-3
        return (f(x+h)-f(x-h))/(2*h)
    return derivative

"""
Marginal rate of substitution of a utility function u(.)
"""
def MRS(u):
    u_x=lambda x,y: prime(lambda z: u(z,y))(x)
    u_y=lambda x,y: prime(lambda z: u(x,z))(y)
    return lambda x,y: u_x(x,y)/u_y(x,y)

"""
If the MRS of u is the same at a few points spread over the box W (the total endowment), return it (0 if only y matters,
inf if only x matters), otherwise None. A constant MRS means straight parallel indifference curves, i.e. u is a monotone
transformation of a linear function (perfect substitutes). A few points can't prove that (e.g. a kink between them),
but they make a wrong guess unlikely. The MRS is compared as the direction of the gradient, so 0 and inf need no special care.
"""
def constant_MRS(u, W, tol=1e-5):
    dt = 1e-4*min(W) # derivative step relative to the box, so that small boxes work too
    gradients = []
    try:
        for fx in (0.03, 0.26, 0.52, 0.77, 0.97):
            for fy in (0.04, 0.29, 0.48, 0.71, 0.96):
                x, y = fx*W[0], fy*W[1]
                gradients.append((prime(lambda z: u(z,y), dt)(x), prime(lambda z: u(x,z), dt)(y)))
        angles = [atan2(u_x, u_y) for u_x, u_y in gradients]
    except (ArithmeticError, ValueError, TypeError): # e.g. log(0), or a complex result
        return None
    if all(u_x == 0 and u_y == 0 for u_x, u_y in gradients) or max(angles) - min(angles) > tol:
        return None
    angle = float(np.mean(angles))
    if angle > pi/2 - tol:
        return float('inf')
    return 0.0 if angle < tol else tan(angle)

"""
a/b and a*b, where 0/0 = 0, a/0 = inf and 0*inf = 0 (for prices and endowments that can be 0 or inf)
"""
def _div(a, b):
    return 0.0 if a == 0 else (float('inf') if b == 0 else a/b)

def _mul(a, b):
    return 0.0 if a == 0 or b == 0 else a*b

"""
bundle (x, y) that maximizes u on the budget line p*x + y = p*w[0] + w[1] (the price of y is 1), for 0 < p < inf
"""
def demand(u, w, p):
    wealth = p*w[0] + w[1]
    def minus_u(x):
        try:
            return -float(u(x, wealth - p*x))
        except (ArithmeticError, ValueError, TypeError):
            return float('inf')
    x = fminbound(minus_u, 0, wealth/p, xtol=1e-10*wealth/p)
    return x, wealth - p*x

"""
root of a decreasing function f(p) for p in (p_min, p_max): start at p_start and double/halve p until f changes sign
"""
def _find_price(f, p_start, p_min=0.0, p_max=float('inf')):
    q = log(p_start)
    direction = 1 if f(p_start) > 0 else -1
    for _ in range(200):
        q_next = q + direction*log(2)
        if not p_min < exp(q_next) < p_max:
            break
        if (f(exp(q_next)) > 0) != (direction > 0):
            return exp(brenth(lambda q: f(exp(q)), *sorted([q, q_next])))
        q = q_next
    return exp(q)

"""
Edgeworth Box parameter determine that to show on the plot
"""

class EdgeBoxParameter:
    #def __init__(self,pareto,core,U1,U2,endow,walras,budget,N):
        #boll_array=[pareto,core,U1,U2,endow,walras,budget]
    def __init__(self,N,pareto=True,core=True,eq=True,budget=True):
        self.N=N
        self.pareto=pareto
        self.core=core
        self.eq=eq
        self.budget=budget
        
defaultEBP=EdgeBoxParameter(100)        

class EdgeBox():
    def __init__(self,u1,u2,IE1,IE2,EBP=defaultEBP):
        self.core=0
        self.pareto=0
        self.eq=0
        self.p=[None,1]
        self.p_weighted=[None,None]
        self.u1=u1
        self.u2=u2
        self.IE1=IE1
        self.IE2=IE2
        self.IE=[IE1[0]+IE2[0],IE1[1]+IE2[1]]
        self.u2_compl=lambda x,y: u2(self.IE[0] - x, self.IE[1] - y)
        self.EBP=EBP
        self.dt=min(self.IE)/float(EBP.N)
        self.X=np.linspace(self.dt,self.IE[0]-self.dt,EBP.N)
        self.Y=np.linspace(self.dt,self.IE[1]-self.dt,EBP.N)
        self.calc_init()
        self.calc()

    # set points for a plot
    # e.g. set_points_for_plot('PARETO', self._pareto)
    # then one can use self.PARETO to plot the function self._pareto
    def set_points_for_plot(self, prop, fn, domain = None):
        if domain is None:
            domain = self.X
        points = list(map(fn, domain)) # set of some points from the budget line
        setattr(self, prop, list(zip(domain, points)))
    
    def calc(self):
        """
        calculate all solutions of the box
        """
        self.calc_pareto()
        self.calc_core()
        self.calc_eq()
        self.calc_budget()
    
    def calc_init(self):
        self.u1(*self.IE1)
        self.UIE1=self.u1(*self.IE1) # utility of the 1-st player at her initial endowment
        self.UIE2=self.u2(*self.IE2) # utility of the 2-nd player at her initial endowment
        self.u_ie_1=lambda x: root(lambda y: self.u1(x,y)-self.UIE1,self.Y[0],self.Y[-1]) # utility function at initial endowment of the 1-st participant
        self.u_ie_2=lambda x: root(lambda y: self.u2(x,y)-self.UIE2,self.Y[0],self.Y[-1])  # utility function at initial endowment of the 2-nd participant
        self.u_ie_2_compl=lambda x: -self.u_ie_2(self.IE[0]-x)+self.IE[1]                   # utility function at initial endowment of the 2-nd participant in terms of the 1-st

        #self.set_points_for_plot('U1', lambda x: correct(x, f_None(self.u_ie_1,x), self.u1, self.UIE1))
        #self.set_points_for_plot('U2', lambda x: correct(x, f_None(self.u_ie_2_compl,x), self.u2_compl, self.UIE2))
        U1 = map(lambda x: correct(x, f_None(self.u_ie_1,x), self.u1, self.UIE1), self.X)
        U2 = map(lambda x: correct(x, f_None(self.u_ie_2_compl,x), self.u2_compl, self.UIE2), self.X)
        self.U1 = list(filter(lambda x: x[0] is not None and x[1] is not None,zip(self.X,U1)))
        self.U2 = list(filter(lambda x: x[0] is not None and x[1] is not None,zip(self.X,U2)))
        U1_sort = sorted(self.U1,key=lambda x: x[1])
        U2_sort = sorted(self.U2,key=lambda x: x[1])
        if len(U1_sort)>0:
            self.U1_min=U1_sort[0]
            self.U1_max=U1_sort[-1]
        else:
            self.U1_min=None
            self.U1_max=None
        if len(U2_sort)>0:
            self.U2_min=U2_sort[0]
            self.U2_max=U2_sort[-1]
        else:
            self.U2_min=None
            self.U2_max=None
        # budget constraint with the price of y set to 1 
        # i.e. p*x + y = p*w1 + w2, then solved for y
        # i.e. y = p*(w1 - x) + w2
        self._B=lambda x,y,p: y - (p*(self.IE1[0] - x) + self.IE1[1])
    
    def calc_pareto(self):
        self.MRS1=MRS(self.u1) # marginal rate of substitution of the 1st participant
        self.MRS2=MRS(self.u2) # marginal rate of substitution of the 2nd participant
        # these can be used as offer/deamnd functions
        # MRS solved for p (i.e. not a function x and y, but x and p): x = f(y,p)
        self.pMRS1x = lambda y,p: root(lambda x: self.MRS1(x, y) - p, self.X[0], self.X[-1])
        # same, but y = g(x, p)
        self.pMRS1y = lambda x,p: root(lambda y: self.MRS1(x, y) - p, self.Y[0], self.Y[-1]) 
        # same for the 2nd participant
        self.pMRS2x = lambda y,p: root(lambda x: self.MRS2(x, y) - p, self.X[0], self.X[-1])
        self.pMRS2y = lambda x,p: root(lambda y: self.MRS2(x, y) - p, self.Y[0], self.Y[-1])
        # complementary demand functions for the 2nd participant (to be represented in terms of the 1st participant's goods)
        self.pMRS2x_compl = lambda y,p: root(lambda x: self.MRS2(self.IE[0] - x,  self.IE[1] - y) - p, self.X[0], self.X[-1]) #lambda y,p: self.IE[0] - self.pMRS2x(y,p)
        self.pMRS2y_compl = lambda x,p: root(lambda y: self.MRS2(self.IE[0] - x, self.IE[1] - y) - p, self.Y[0], self.Y[-1]) #lambda x,p: self.IE[1] - self.pMRS2y(x,p)
        #self.pMRS1 = lambda y,p: root(lambda x: self.MRS1(x, y) - p, self.X[0], self.X[-1]) # marginal rate of substitution of the 1st participant in terms of the price
        # ratio of marginal rates of substitution:
        self.mrs_ratio = lambda x,y: self.MRS1(x,y)/self.MRS2(self.IE[0]-x,self.IE[1]-y)
        self._pareto = lambda x: root(lambda y: self.mrs_ratio(x,y) - 1, self.Y[0], self.Y[-1]) # Pareto solutions in functional form
        # perfect substitutes: the solutions are (partly) on the edges of the box, where MRS1 = MRS2 doesn't hold
        self.M = [constant_MRS(self.u1, self.IE), constant_MRS(self.u2, self.IE)] # constant MRS of each participant, or None
        self.linear = self.M != [None, None]
        if self.linear:
            self._calc_linear()
            return
        #self._pareto=lambda x: root(lambda y: _(self.MRS1, x, y)/_(self.MRS2, self.IE[0] - x, self.IE[1] - y) - 1, self.Y[0], self.Y[-1]) # Pareto solutions in functional form
        self.set_points_for_plot('PARETO', lambda x: f_None(self._pareto,x))
        # ---
        # Point where Pareto efficient allocation is equivalent to the initial endowment (their utilities are equal) for the 1st participant
        # an empty indifference curve (e.g. zero utility at a corner endowment) does not bound the core
        PU1_X = self.X[0] if self.U1_min is None else root(lambda x: _(self._pareto,x) - _(self.u_ie_1,x), self.U1_min[0], self.U1_max[0])
        # Point where Pareto efficient allocation is equivalent to the initial endowment (their utilities are equal) for the 2ns participant
        PU2_X = self.X[-1] if self.U2_min is None else root(lambda x: _(self._pareto,x) - _(self.u_ie_2_compl,x), self.U2_min[0], self.U2_max[0])
        PU1_Y = self.u_ie_1(PU1_X)
        PU2_Y = self.u_ie_2_compl(PU2_X)
        self.PU1 = [PU1_X,PU1_Y]
        self.PU2 = [PU2_X,PU2_Y]
        # in the budget constraint, replace the price parameter with MRS, thus the price parameter is gone:
        self._Bx = lambda x: root(lambda y: _(self._B,x,y,_(self.MRS1,x,y)),self.Y[0],self.Y[-1])
        
    def _gradient(self, i, x, y):
        """unit gradient of the i-th participant's (0 or 1) utility at her own bundle (x, y), i.e. the direction of her MRS"""
        if self.M[i] is not None:
            angle = pi/2 if self.M[i] == float('inf') else atan2(self.M[i], 1)
        else:
            u = (self.u1, self.u2)[i]
            angle = atan2(prime(lambda z: u(z, y))(x), prime(lambda z: u(x, z))(y))
        return np.array([np.sin(angle), np.cos(angle)])

    def _improvable(self, g1, g2, feasible, eps=1e-9):
        """
        whether moving the 1st participant's bundle in some feasible direction d makes one participant better off and
        none worse off: g1.d >= 0 and g2.d >= 0, one of them strictly (g1, g2 are the directions in which each one
        gains, in the 1st participant's coordinates; feasible(d) tells whether d stays in the box). In 2D it is enough
        to check the borders of these half-planes and of the box as candidate directions
        """
        perpendicular = lambda g: np.array([g[1], -g[0]])
        candidates = [np.array(d, dtype=float) for d in [(1, 0), (-1, 0), (0, 1), (0, -1)]]
        candidates += [s*perpendicular(g) for g in (g1, g2) for s in (1, -1)]
        return any(feasible(d) and g1 @ d >= -eps and g2 @ d >= -eps and (g1 @ d > eps or g2 @ d > eps) for d in candidates)

    def _calc_linear(self):
        """
        Pareto set, core and equilibrium when at least one participant has perfect substitutes (constant MRS)
        """
        (Wx, Wy), (w1x, w1y), (w2x, w2y) = self.IE, self.IE1, self.IE2
        g1 = lambda x, y: self._gradient(0, x, y)
        g2 = lambda x, y: -self._gradient(1, Wx - x, Wy - y) # in the 1st participant's coordinates
        # same MRS, with the tolerance of constant_MRS (transformations like log(x+y) are detected less precisely)
        if self.M[0] is not None and self.M[1] is not None and abs(atan(self.M[0]) - atan(self.M[1])) < 1e-5:
            # same constant MRS: no trade is profitable, every allocation is Pareto efficient (PARETO is the whole box,
            # left empty here), the core is the common indifference line through the endowment
            p = self.M[0]
            self.PARETO = []
            if p == float('inf'):
                self.CORE = [(w1x, y) for y in self.Y]
            else:
                self.CORE = [(x, w1y - p*(x - w1x)) for x in self.X if 0 <= w1y - p*(x - w1x) <= Wy]
            EQ1 = [w1x, w1y]
        else:
            # Pareto set: interior points with MRS1 = MRS2 (same gradient direction), and edge points where no feasible
            # move improves on them (e.g. at y1 = 0 the 1st participant has no y to pay for more x).
            # Gradients on the edges are taken at the nearest grid point inside the box, to stay in the utilities' domain
            X0, X1, Y0, Y1 = self.X[0], self.X[-1], self.Y[0], self.Y[-1]
            def angle_gap(x, y): # sine of the angle between the two gradients: 0 where MRS1 = MRS2, < 0 where MRS1 < MRS2
                a, b = g1(x, y), -g2(x, y)
                return float(a[0]*b[1] - a[1]*b[0])
            efficient = []
            for x in self.X:
                a0, a1 = f_None(lambda y: angle_gap(x, y), Y0), f_None(lambda y: angle_gap(x, y), Y1)
                # with convex preferences MRS1 - MRS2 grows with y, so its root (smooth, or a jump at a kink as with
                # min(x,y), where MRS2 lies between the MRS1 on both sides) is efficient; a root the other way round
                # (e.g. at the kink of max(x,y), which isn't convex) is where both would gain from moving away
                if a0 is not None and a1 is not None and a0 < 0 < a1:
                    efficient.append((x, brenth(lambda y: angle_gap(x, y), Y0, Y1)))
            edges = [(x, 0.0, x, Y0) for x in self.X] + [(x, Wy, x, Y1) for x in self.X] \
                  + [(0.0, y, X0, y) for y in self.Y] + [(Wx, y, X1, y) for y in self.Y] \
                  + [(0.0, 0.0, X0, Y0), (0.0, Wy, X0, Y1), (Wx, 0.0, X1, Y0), (Wx, Wy, X1, Y1)] # corners
            for x, y, x_in, y_in in edges: # point on the edge, and the point inside where the gradients are taken
                feasible = lambda d: (x > 0 or d[0] >= 0) and (x < Wx or d[0] <= 0) and (y > 0 or d[1] >= 0) and (y < Wy or d[1] <= 0)
                if f_None(lambda _: not self._improvable(g1(x_in, y_in), g2(x_in, y_in), feasible), None):
                    efficient.append((x, y))
            self.PARETO = sorted(set(efficient)) # a path through the box, ordered by x, then y
            at_least = lambda u, x, y, level: f_None(lambda _: u(x, y) >= level - 1e-9*abs(level), None)
            self.CORE = [(x, y) for x, y in self.PARETO if at_least(self.u1, x, y, self.UIE1) and at_least(self.u2_compl, x, y, self.UIE2)]
            if self.M[0] is not None and self.M[1] is not None:
                EQ1, p = self._eq_both_linear()
            elif self.M[0] is not None:
                EQ1, p = self._eq_one_linear(self.M[0], self.IE1, self.u2, self.IE2)
            else:
                EQ2, p = self._eq_one_linear(self.M[1], self.IE2, self.u1, self.IE1)
                EQ1 = [Wx - EQ2[0], Wy - EQ2[1]]
        self.PU1, self.PU2 = (list(self.CORE[0]), list(self.CORE[-1])) if self.CORE else (list(EQ1), list(EQ1))
        self.EQ1, self.EQ2, self.p = list(EQ1), [Wx - EQ1[0], Wy - EQ1[1]], p

    def _eq_both_linear(self):
        """
        closed-form equilibrium for two different constant MRS: the price is between them, and it is the ratio of what
        the buyer of x can pay (her y) to what the seller has (her x), unless that's outside, then one of them is indifferent
        """
        (Wx, Wy), (w1x, w1y), (w2x, w2y) = self.IE, self.IE1, self.IE2
        m1, m2 = self.M
        if m1 > m2: # the 1st participant buys x
            p = min(max(_div(w1y, w2x), m2), m1)
            return [min(Wx, w1x + _div(w1y, p)), max(0.0, w1y - _mul(p, w2x))], p
        # the 1st participant sells x
        p = min(max(_div(w2y, w1x), m1), m2)
        return [max(0.0, w1x - _div(w2y, p)), min(Wy, w1y + _mul(p, w1x))], p

    def _eq_one_linear(self, m, w, u_other, w_other):
        """
        equilibrium when one participant has a constant MRS m (and endowment w), the other has utility u_other:
        at p = m the linear one takes whatever the other one doesn't demand, if that fits into the box,
        otherwise she spends everything on one good and p solves the market for x.
        Returns the linear participant's bundle and the price
        """
        Wx, Wy = self.IE
        wealth = lambda p: p*w[0] + w[1]
        if 0 < m < float('inf'):
            x_other, y_other = demand(u_other, w_other, m)
            x, y = Wx - x_other, Wy - y_other
            if x >= -1e-9*Wx and y >= -1e-9*Wy:
                return [max(x, 0.0), max(y, 0.0)], m
            buys_x = y < 0 # the other one wants too much y, so x has to be cheaper than m for the linear one
        else:
            buys_x = m == float('inf')
        if buys_x: # p < m: the linear participant spends everything on x
            p = _find_price(lambda p: wealth(p)/p + demand(u_other, w_other, p)[0] - Wx, min(m, 1.0), p_max=m)
            return [wealth(p)/p, 0.0], p
        # p > m: the linear participant spends everything on y
        p = _find_price(lambda p: demand(u_other, w_other, p)[0] - Wx, max(m, 1.0), p_min=m)
        return [0.0, wealth(p)], p

    def calc_core(self):
        if self.linear: # already done in _calc_linear
            return
        # materialize CORE_X: it's consumed twice below (as a lazy filter, map and zip would share it)
        CORE_X = [x for x in self.X if self.PU1[0] <= x <= self.PU2[0]]
        CORE_Y = [self._pareto(x) for x in CORE_X]
        self.CORE = list(zip(CORE_X,CORE_Y)) # set of some solutions in the core (could be one, could be many or none)

    def calc_eq(self):
        if not self.linear: # otherwise EQ1, EQ2 and p are already set by _calc_linear
            EQ_X1=root(lambda x: _(self._pareto, x) - _(self._Bx, x), self.PU1[0], self.PU2[0])
            EQ_Y1=self._pareto(EQ_X1)
            EQ_X2=self.IE[0]-EQ_X1
            EQ_Y2=self.IE[1]-EQ_Y1
            self.EQ1=[EQ_X1,EQ_Y1] # equilibrium solution for the 1st participant
            self.EQ2=[EQ_X2,EQ_Y2] # equilibrium solution for the 2nd participant
            self.p=self.MRS1(*self.EQ1) # price vector
        self.p_weighted=[1.0, 0.0] if self.p == float('inf') else [self.p/(self.p+1),1/(self.p+1)]
        self.UEQ1=self.u1(*self.EQ1) # value of utility function of the 1st participant at her equilibrium point (functional form)
        self.UEQ2=self.u2(*self.EQ2) # value of utility function of the 2nd participant at her equilibrium point (functional form)

        self.u_eq_1=lambda x: root(lambda y: self.u1(x,y)-self.UEQ1,self.Y[0],self.Y[-1]) 
        self.u_eq_2=lambda x: root(lambda y: self.u2(x,y)-self.UEQ2,self.Y[0],self.Y[-1])
        self.u_eq_2_compl=lambda x: -self.u_eq_2(self.IE[0]-x)+self.IE[1]
        
        self.set_points_for_plot('U1_EQ', lambda x: correct(x, f_None(self.u_eq_1,x), self.u1, self.UEQ1))
        self.set_points_for_plot('U2_EQ', lambda x: correct(x, f_None(self.u_eq_2_compl,x), self.u2_compl, self.UEQ2))
        
    def calc_budget(self,price=None):
        if price is None:
            price=self.p
        if price == float('inf'): # only x has value: the budget line is vertical
            self.Bp=lambda x: float('nan')
            self.BUDGET=[(self.IE1[0], y) for y in self.Y]
            return
        self.Bp=lambda x: price*self.IE1[0]+self.IE1[1]-price*x # budget line (functional form)
        self.set_points_for_plot('BUDGET', self.Bp)

    def _utility_grid(self, u, n=200):
        """
        values of u on a regular grid over the whole box (NaN where u can't be evaluated);
        used to draw indifference curves as contours, which, unlike curves y(x), can have vertical parts and kinks
        """
        xs = np.linspace(0, self.IE[0], n)
        ys = np.linspace(0, self.IE[1], n)
        def safe_u(x, y):
            try:
                return float(u(x, y))
            except (ArithmeticError, ValueError, TypeError): # e.g. log(0), or a complex result
                return np.nan
        return xs, ys, np.array([[safe_u(x, y) for x in xs] for y in ys])

    def _plot_indifference_curve(self, grid, level, **style):
        """
        draw the level set {u = level} of a utility on a grid from _utility_grid
        returns the contour set, and a line to represent it in the legend
        """
        xs, ys, Z = grid
        contour = None
        if np.nanmin(Z) <= level <= np.nanmax(Z): # otherwise there's nothing to draw
            contour = plt.contour(xs, ys, Z, levels=[level], colors=style['color'], linestyles=style.get('ls', 'solid'))
        return contour, Line2D([], [], **style)

    def plot(self, graphs = ['utility', 'pareto', 'budget', 'core', 'eq'], fname=None, equal_axis=False):
        standard_graphs = ['utility', 'pareto', 'budget', 'core', 'eq']
        plot_endow,=plt.plot(self.IE1[0],self.IE1[1],color="grey",marker="o")
        supply_1 = self.IE1[0] + self.IE2[0]
        supply_2 = self.IE1[1] + self.IE2[1]
        plot_upper_limit, = plt.plot([0, supply_1], [supply_2, supply_2], color="grey", linewidth=.5)
        plot_right_limit, = plt.plot([supply_1, supply_1], [0, supply_2], color="grey", linewidth=.5)
        #plt.annotate("IE", (self.IE1[0], self.IE1[1]), textcoords="offset points", xytext=(5,5), ha='right')
        #m=max(self.IE[0],self.IE[1])
        #plt.axis([0, m, 0, m])
        if equal_axis:
            # Set the aspect ratio to be equal, so that the plot is not skewed
            plt.gca().set_aspect('equal', adjustable='box')
        margin_scale = 1.15
        plt.axis([0, supply_1*margin_scale, 0, supply_2*margin_scale])
        _plots = {}
        if 'utility' in graphs or 'eq' in graphs:
            # both in the 1st participant's coordinates
            grid_u1 = self._utility_grid(self.u1)
            grid_u2 = self._utility_grid(self.u2_compl)
        if 'utility' in graphs:
            _, plot_U1 = self._plot_indifference_curve(grid_u1, self.UIE1, color="blue")
            _, plot_U2 = self._plot_indifference_curve(grid_u2, self.UIE2, color="brown")
            _plots['utility'] = [plot_U1, plot_U2]
        # with perfect substitutes the Pareto set and the core can fall apart into pieces (on the edges and inside)
        pieces = (lambda points: break_gaps(points, 0.1*max(self.IE))) if self.linear else (lambda points: points)
        if 'pareto' in graphs:
            plot_pareto,=plt.plot(*unpack(pieces(self.PARETO)),linewidth=2,color="red")
            _plots['pareto'] = [plot_pareto]
        if 'core' in graphs:
            plot_core,=plt.plot(*unpack(pieces(self.CORE)),color="orange",linewidth=5)
            _plots['core'] = [plot_core]
        if 'eq' in graphs:
            _, plot_U1_EQ = self._plot_indifference_curve(grid_u1, self.UEQ1, ls='--', color="blue")
            _, plot_U2_EQ = self._plot_indifference_curve(grid_u2, self.UEQ2, ls='--', color="brown")
            plot_walras,=plt.plot(self.EQ1[0],self.EQ1[1],color="black",marker="o")
            # [p=(%s;1)] % ,self.p
            # Adding the price vector
            p_x, p_y = (1, 0) if self.p == float('inf') else (self.p, 1) # direction of the price vector
            plt.quiver(self.EQ1[0], self.EQ1[1], p_x, p_y, angles='xy', scale_units='xy', scale=1, color='green')
            # annotation for the vector
            plt.text(self.EQ1[0] + p_x * 1.15, self.EQ1[1] + p_y * 1.15, 'p', horizontalalignment='right', verticalalignment='top', fontweight='bold')
            _plots['eq'] = [plot_U1_EQ, plot_U2_EQ, plot_walras]
        if 'budget' in graphs:
            plot_budget,=plt.plot(*unpack(self.BUDGET),color="green")
            #plt.plot(self.PU1[0],self.PU1[1],color="blue",marker="o")
            #plt.plot(self.PU2[0],self.PU2[1],color="brown",marker="o")
            _plots['budget'] = [plot_budget]

        plt.title("Edgeworth Box")
        legends = {
            'pareto': ['Pareto'],
            'utility': ['init. U1', 'init U2'],
            'core': ['Core'],
            'eq': ['U1 at eq.', 'U2 at eq.', 'Walras eq.'],
            'budget': ['Budget line'],
        }

        # Add non-standard graphs, i.e. those that user adds manually (customization)
        non_standard_graphs = [graph for graph in graphs if graph not in standard_graphs]
        for non_standard_graph in non_standard_graphs:
            prop = getattr(self, non_standard_graph, None)
            if prop is not None:
                tmp_plot, = plt.plot(*unpack(prop), label=non_standard_graph)
                _plots[non_standard_graph] = [tmp_plot]
                legends[non_standard_graph] = [non_standard_graph]

        labels = ['init. endow.'] + sum([legends[graph] for graph in graphs if graph in legends], [])
        plots = [plot_endow] + sum([_plots[graph] for graph in graphs if graph in _plots], [])
        plt.legend(plots, labels)
        #Axes Dscription
        plt.xlabel("Units of 1-st good")
        plt.ylabel("Units of 2-nd good")
        plt.grid()
        if fname is not None:
            plt.savefig(fname)
            plt.close()
        else:
            plt.show(block=False)