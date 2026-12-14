"""Check only scalar constants and finite-dimensional algebra of the two supplements.
The analytic estimates, QFT inputs and positivity of the residue contraction are not tested.
"""
from virasoro import need
from flint import arb, ctx
import sympy as sp

def geometry():
    ctx.prec = 160
    p = arb.pi()/2
    a = arb('.653')
    w = arb('.812')
    r = (p*a).tan().asinh()/p
    def tail(t):
        return (-t*w).exp()*(t*w+1)/(t*t)
    j = 2*(tail(p)-tail(3*p))
    need(r < w and j > arb('.505'))
    need(1/(p*arb('.727')).cos() < arb('2.5'))
    need(((1+a)**2+arb('.25')).sqrt()-1 < arb('.727'))
    need(a**2 > arb('.4') and a*(1+a)/2 > arb('.4'))
    need(arb('.4') + arb('.5') > arb('.625'))
    low,high = arb('1.43'),arb('1.724')
    need(2 < low**2 and high**2 < 3)
    c = (high**2-arb('.25')).sqrt()
    need(c < arb('1.650') and (p/7).sin() < arb('.28') < 1/(2*high))
    print('r(.653) =',r)
    print('lower estimate on J(.653) =',j)
    print('BBA transverse upper threshold =',c)
    print('strip comparison margin at least',1+a-c)

def algebra():
    u = sp.symbols("u", nonzero=True)
    t = lambda x: 2*sp.chebyshevt(7,x/2)
    product = sp.factor(u**6*(t(u)*t(1/u)-1))
    need(sp.expand(product+7*(u**2-1)**2*(u**4-3*u**2+1)*(u**4-4*u**2+1))==0)
    need(sp.expand((u*u-u-1)*(u*u+u-1))==u**4-3*u**2+1)
    need(sp.simplify(2*sp.cos(sp.pi/5)-(1+sp.sqrt(5))/2)==0)
    print('elimination =',product)
    # Test the row/column and conjugation conventions in a nonorthogonal complex basis.
    i = sp.I
    l = sp.Matrix([1+i, 2, i])
    d = sp.Matrix([[3,1,i],[4,i,2],[1-i,5,3]])
    g = sp.Matrix([[1,i,0],[3,2,1],[2,1-i,4]])
    K = g.H*g
    a = K.inv()*(g.T*l).conjugate()
    row = a.T*(g.T*d*g)
    base = l.H*d
    need((g*a-l.conjugate()).applyfunc(sp.simplify)==sp.zeros(3,1))
    need(sp.simplify((row*K.inv()*row.H-base*base.H)[0])==0)
    print('complex Gram matrix covariance check passed')
if __name__=='__main__':
    geometry()
    algebra()

