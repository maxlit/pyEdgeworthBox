import numpy as np
import matplotlib.pyplot as plt
from math import copysign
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
    def mrs(x,y):
        du_y = u_y(x,y)
        du_x = u_x(x,y)
        if du_y == 0:
            if du_x == 0:
                return float("nan")
            return float("inf") if du_x > 0 else float("-inf")
        return du_x/du_y
    return mrs

def _inv_mrs(mrs, x, y):
    val = mrs(x, y)
    if val == 0:
        return float("inf")
    if np.isinf(val):
        return 0.0
    return 1.0 / val

def _safe_root(f, a, b, default):
    if a >= b:
        return default
    try:
        fa = f(a)
        fb = f(b)
    except (ValueError, ZeroDivisionError):
        return default
    if np.isnan(fa) or np.isnan(fb):
        return default
    if fa == 0:
        return a
    if fb == 0:
        return b
    if fa * fb < 0:
        return brenth(f, a, b)
    return default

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
    
    def _active_goods(self, u):
        """Return 'both', 'x', 'y', or None based on which goods u depends on inside the box."""
        idx_x = sorted(set([0, len(self.X)//4, len(self.X)//2, (3*len(self.X))//4, len(self.X)-1]))
        idx_y = sorted(set([0, len(self.Y)//4, len(self.Y)//2, (3*len(self.Y))//4, len(self.Y)-1]))
        xs = [self.X[i] for i in idx_x]
        ys = [self.Y[j] for j in idx_y]
        depends_x = any(u(x, y) != u(xs[0], y) for y in ys for x in xs[1:])
        depends_y = any(u(x, y) != u(x, ys[0]) for x in xs for y in ys[1:])
        if depends_x and depends_y:
            return 'both'
        if depends_x:
            return 'x'
        if depends_y:
            return 'y'
        return None

    def _single_good_ic(self, goods, point):
        """Build indifference curve points (in player 1 coordinates) for a single-good utility."""
        x0, y0 = point
        if goods == 'y':
            return [(x, y0) for x in self.X]
        if goods == 'x':
            return [(x0, y) for y in self.Y]
        return []

    def _set_ic_bounds(self, prefix, points):
        pts_sort = sorted(points, key=lambda p: p[1])
        if len(pts_sort) > 0:
            setattr(self, f'{prefix}_min', pts_sort[0])
            setattr(self, f'{prefix}_max', pts_sort[-1])
        else:
            setattr(self, f'{prefix}_min', None)
            setattr(self, f'{prefix}_max', None)

    def _calc_single_good(self):
        """Handle Pareto set, core, and Walrasian equilibrium when at least one utility depends on a single good."""
        g1, g2 = self._goods1, self._goods2
        W_x, W_y = self.IE
        w1x, w1y = self.IE1
        w2x, w2y = self.IE2
        eps = self.dt * 1e-2

        # Scenario A: each player cares about a different single good -> unique corner optimum
        if (g1, g2) == ('y', 'x'):
            eq1 = [0.0, W_y]
            if w1x == 0 and w2y == 0:
                p = 1.0
            elif w1x == 0:
                p = float('inf')
            elif w2y == 0:
                p = 0.0
            else:
                p = w2y / w1x
            self.PARETO = [tuple(eq1)]
            self.PU1 = list(eq1)
            self.PU2 = list(eq1)
            self.CORE = [tuple(eq1)]
            self.EQ1 = eq1
            self.p = p
        elif (g1, g2) == ('x', 'y'):
            eq1 = [W_x, 0.0]
            if w2x == 0 and w1y == 0:
                p = 1.0
            elif w2x == 0:
                p = float('inf')
            elif w1y == 0:
                p = 0.0
            else:
                p = w1y / w2x
            self.PARETO = [tuple(eq1)]
            self.PU1 = list(eq1)
            self.PU2 = list(eq1)
            self.CORE = [tuple(eq1)]
            self.EQ1 = eq1
            self.p = p
        # Scenario C: both players care about the same single good (or constant utility)
        elif g1 == 'y' and g2 == 'y':
            line = [(x, w1y) for x in self.X]
            self.PARETO = list(line)
            self.PU1 = [self.X[0], w1y]
            self.PU2 = [self.X[-1], w1y]
            self.CORE = list(line)
            self.EQ1 = [float(w1x), float(w1y)]
            self.p = 0.0
        elif g1 == 'x' and g2 == 'x':
            line = [(w1x, y) for y in self.Y]
            self.PARETO = list(line)
            self.PU1 = [w1x, self.Y[0]]
            self.PU2 = [w1x, self.Y[-1]]
            self.CORE = list(line)
            self.EQ1 = [float(w1x), float(w1y)]
            self.p = float('inf')
        # Scenario B: one player cares about a single good, the other cares about both goods
        elif (g1, g2) == ('y', 'both'):
            # Pareto set is the left edge x1 = 0
            self.PARETO = [(0.0, y) for y in self.Y]
            y1_min = float(w1y)
            if self.u2(W_x, eps) >= self.UIE2:
                y1_max = W_y
            elif self.u2(W_x, W_y - eps) <= self.UIE2:
                y1_max = y1_min
            else:
                y1_max = _safe_root(lambda y: self.u2(W_x, W_y - y) - self.UIE2, eps, W_y - eps, y1_min)
            self.PU1 = [0.0, y1_min]
            self.PU2 = [0.0, y1_max]
            self.CORE = [(0.0, y) for y in self.Y if y1_min <= y <= y1_max] or [(0.0, y1_min)]
            if w2y == 0:
                eq_y = W_y
                p = 0.0
            elif w1x == 0:
                eq_y = float(w1y)
                p = self.MRS2(W_x, w2y)
            else:
                eq_y = _safe_root(lambda y: self.MRS2(W_x, W_y - y) - (y - w1y) / w1x, w1y + eps, W_y - eps, W_y)
                p = (eq_y - w1y) / w1x
            self.EQ1 = [0.0, eq_y]
            self.p = p
        elif (g1, g2) == ('x', 'both'):
            # Pareto set is the bottom edge y1 = 0
            self.PARETO = [(x, 0.0) for x in self.X]
            x1_min = float(w1x)
            if self.u2(eps, W_y) >= self.UIE2:
                x1_max = W_x
            elif self.u2(W_x - eps, W_y) <= self.UIE2:
                x1_max = x1_min
            else:
                x1_max = _safe_root(lambda x: self.u2(W_x - x, W_y) - self.UIE2, eps, W_x - eps, x1_min)
            self.PU1 = [x1_min, 0.0]
            self.PU2 = [x1_max, 0.0]
            self.CORE = [(x, 0.0) for x in self.X if x1_min <= x <= x1_max] or [(x1_min, 0.0)]
            if w2x == 0:
                eq_x = W_x
                p = float('inf')
            elif w1y == 0:
                eq_x = float(w1x)
                p = self.MRS2(w2x, W_y)
            else:
                eq_x = _safe_root(lambda x: _inv_mrs(self.MRS2, W_x - x, W_y) - (x - w1x) / w1y, w1x + eps, W_x - eps, W_x)
                p = w1y / (eq_x - w1x)
            self.EQ1 = [eq_x, 0.0]
            self.p = p
        elif (g1, g2) == ('both', 'y'):
            # Pareto set is the right edge x1 = W_x
            self.PARETO = [(W_x, y) for y in self.Y]
            y1_max = float(w1y)
            if self.u1(W_x, eps) >= self.UIE1:
                y1_min = 0.0
            elif self.u1(W_x, W_y - eps) <= self.UIE1:
                y1_min = y1_max
            else:
                y1_min = _safe_root(lambda y: self.u1(W_x, y) - self.UIE1, eps, W_y - eps, y1_max)
            self.PU1 = [W_x, y1_min]
            self.PU2 = [W_x, y1_max]
            self.CORE = [(W_x, y) for y in self.Y if y1_min <= y <= y1_max] or [(W_x, y1_max)]
            if w1y == 0:
                eq_y = 0.0
                p = 0.0
            elif w2x == 0:
                eq_y = float(w1y)
                p = self.MRS1(W_x, w1y)
            else:
                eq_y = _safe_root(lambda y: self.MRS1(W_x, y) - (w1y - y) / w2x, eps, w1y - eps, 0.0)
                p = (w1y - eq_y) / w2x
            self.EQ1 = [W_x, eq_y]
            self.p = p
        elif (g1, g2) == ('both', 'x'):
            # Pareto set is the top edge y1 = W_y
            self.PARETO = [(x, W_y) for x in self.X]
            x1_max = float(w1x)
            if self.u1(eps, W_y) >= self.UIE1:
                x1_min = 0.0
            elif self.u1(W_x - eps, W_y) <= self.UIE1:
                x1_min = x1_max
            else:
                x1_min = _safe_root(lambda x: self.u1(x, W_y) - self.UIE1, eps, W_x - eps, x1_max)
            self.PU1 = [x1_min, W_y]
            self.PU2 = [x1_max, W_y]
            self.CORE = [(x, W_y) for x in self.X if x1_min <= x <= x1_max] or [(x1_max, W_y)]
            if w1x == 0:
                eq_x = 0.0
                p = float('inf')
            elif w2y == 0:
                eq_x = float(w1x)
                p = self.MRS1(w1x, W_y)
            else:
                eq_x = _safe_root(lambda x: _inv_mrs(self.MRS1, x, W_y) - (w1x - x) / w2y, eps, w1x - eps, 0.0)
                p = w2y / (w1x - eq_x)
            self.EQ1 = [eq_x, W_y]
            self.p = p
        else:
            # Degenerate constant utility fallback
            self.PARETO = [(float(w1x), float(w1y))]
            self.PU1 = [float(w1x), float(w1y)]
            self.PU2 = [float(w1x), float(w1y)]
            self.CORE = [(float(w1x), float(w1y))]
            self.EQ1 = [float(w1x), float(w1y)]
            self.p = 1.0

        self.EQ2 = [W_x - self.EQ1[0], W_y - self.EQ1[1]]

    def calc_init(self):
        self.u1(*self.IE1)
        self.UIE1=self.u1(*self.IE1) # utility of the 1-st player at her initial endowment
        self.UIE2=self.u2(*self.IE2) # utility of the 2-nd player at her initial endowment
        self._goods1 = self._active_goods(self.u1)
        self._goods2 = self._active_goods(self.u2)
        self._is_single_good = not (self._goods1 == 'both' and self._goods2 == 'both')
        self.u_ie_1=lambda x: root(lambda y: self.u1(x,y)-self.UIE1,self.Y[0],self.Y[-1]) # utility function at initial endowment of the 1-st participant
        self.u_ie_2=lambda x: root(lambda y: self.u2(x,y)-self.UIE2,self.Y[0],self.Y[-1])  # utility function at initial endowment of the 2-nd participant
        self.u_ie_2_compl=lambda x: -self.u_ie_2(self.IE[0]-x)+self.IE[1]                   # utility function at initial endowment of the 2-nd participant in terms of the 1-st

        if self._goods1 == 'both':
            U1 = map(lambda x: correct(x, f_None(self.u_ie_1,x), self.u1, self.UIE1), self.X)
            self.U1 = list(filter(lambda x: x[0] is not None and x[1] is not None,zip(self.X,U1)))
        else:
            self.U1 = self._single_good_ic(self._goods1, self.IE1)
        if self._goods2 == 'both':
            U2 = map(lambda x: correct(x, f_None(self.u_ie_2_compl,x), self.u2_compl, self.UIE2), self.X)
            self.U2 = list(filter(lambda x: x[0] is not None and x[1] is not None,zip(self.X,U2)))
        else:
            self.U2 = self._single_good_ic(self._goods2, self.IE1)
        self._set_ic_bounds('U1', self.U1)
        self._set_ic_bounds('U2', self.U2)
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
        if self._is_single_good:
            self._calc_single_good()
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
        
    def calc_core(self):
        if self._is_single_good:
            return
        # materialize CORE_X: it's consumed twice below (as a lazy filter, map and zip would share it)
        CORE_X = [x for x in self.X if self.PU1[0] <= x <= self.PU2[0]]
        CORE_Y = [self._pareto(x) for x in CORE_X]
        self.CORE = list(zip(CORE_X,CORE_Y)) # set of some solutions in the core (could be one, could be many or none)

    def calc_eq(self):
        if not self._is_single_good:
            EQ_X1=root(lambda x: _(self._pareto, x) - _(self._Bx, x), self.PU1[0], self.PU2[0])
            EQ_Y1=self._pareto(EQ_X1)
            EQ_X2=self.IE[0]-EQ_X1
            EQ_Y2=self.IE[1]-EQ_Y1
            self.EQ1=[EQ_X1,EQ_Y1] # equilibrium solution for the 1st participant
            self.EQ2=[EQ_X2,EQ_Y2] # equilibrium solution for the 2nd participant
            self.p=self.MRS1(*self.EQ1) # price vector
        if np.isinf(self.p):
            self.p_weighted=[1.0, 0.0] if self.p > 0 else [-1.0, 0.0]
        else:
            self.p_weighted=[self.p/(self.p+1),1/(self.p+1)]
        self.UEQ1=self.u1(*self.EQ1) # value of utility function of the 1st participant at her equilibrium point (functional form)
        self.UEQ2=self.u2(*self.EQ2) # value of utility function of the 2nd participant at her equilibrium point (functional form)

        self.u_eq_1=lambda x: root(lambda y: self.u1(x,y)-self.UEQ1,self.Y[0],self.Y[-1]) 
        self.u_eq_2=lambda x: root(lambda y: self.u2(x,y)-self.UEQ2,self.Y[0],self.Y[-1])
        self.u_eq_2_compl=lambda x: -self.u_eq_2(self.IE[0]-x)+self.IE[1]
        
        if self._goods1 == 'both':
            self.set_points_for_plot('U1_EQ', lambda x: correct(x, f_None(self.u_eq_1,x), self.u1, self.UEQ1))
        else:
            self.U1_EQ = self._single_good_ic(self._goods1, self.EQ1)
        if self._goods2 == 'both':
            self.set_points_for_plot('U2_EQ', lambda x: correct(x, f_None(self.u_eq_2_compl,x), self.u2_compl, self.UEQ2))
        else:
            self.U2_EQ = self._single_good_ic(self._goods2, self.EQ1)
        
    def calc_budget(self,price=None):
        if price is None:
            price=self.p
        if np.isinf(price):
            self.Bp = lambda x: float('inf')
            self.BUDGET = [(self.IE1[0], y) for y in self.Y]
            return
        self.Bp=lambda x: price*self.IE1[0]+self.IE1[1]-price*x # budget line (functional form)
        self.set_points_for_plot('BUDGET', self.Bp)        
    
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
        if 'utility' in graphs:
            plot_U1,=plt.plot(*unpack(self.U1),color="blue")
            plot_U2,=plt.plot(*unpack(self.U2),color="brown")
            _plots['utility'] = [plot_U1, plot_U2]
        if 'pareto' in graphs:
            pareto_marker = 'o' if len(self.PARETO) == 1 else None
            plot_pareto,=plt.plot(*unpack(self.PARETO),linewidth=2,color="red",marker=pareto_marker)
            _plots['pareto'] = [plot_pareto]
        if 'core' in graphs:
            core_marker = 'o' if len(self.CORE) == 1 else None
            plot_core,=plt.plot(*unpack(self.CORE),color="orange",linewidth=5,marker=core_marker)
            _plots['core'] = [plot_core]
        if 'eq' in graphs:
            plot_U1_EQ,=plt.plot(*unpack(self.U1_EQ),ls='--',color="blue")
            plot_U2_EQ,=plt.plot(*unpack(self.U2_EQ),ls='--',color="brown")
            plot_walras,=plt.plot(self.EQ1[0],self.EQ1[1],color="black",marker="o")
            # [p=(%s;1)] % ,self.p
            # Adding the price vector (normalize horizontal vector when p is infinite)
            if np.isfinite(self.p):
                px, py = self.p, 1.0
            elif np.isinf(self.p):
                px, py = (1.0 if self.p > 0 else -1.0), 0.0
            else:
                px, py = None, None
            if px is not None and py is not None:
                plt.quiver(self.EQ1[0], self.EQ1[1], px, py, angles='xy', scale_units='xy', scale=1, color='green')
                # annotation for the vector
                plt.text(self.EQ1[0] + px * 1.15, self.EQ1[1] + py * 1.15, 'p', horizontalalignment='right', verticalalignment='top', fontweight='bold')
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