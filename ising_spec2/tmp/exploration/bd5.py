import numpy as np
from scipy.optimize import least_squares
B=(1+5**.5)/2
D=B*2*np.cos(7*np.pi/30)
m=B*D
d=(D**2-B**2)/m
def vals(z):
    h,w,n,r=z
    l=(.618+(d-.618)*w)
    a=(h-l-1j*w)/2;b=h-a;c=b.conjugate()
    y=n+1j*r
    t=a*a.conjugate()
    p=[2, a];q=[3,b,b*b-2*y*c]
    for i in range(2,30):
        p.append(a*p[-1]-a*a/t*p[-2])
        if i>2:q.append(b*q[-1]-y*c*q[-2]+y*q[-3])
    return np.array([(p[i]+q[i]).imag/(1+abs(q[i])) for i in [7,11,13,17,19,23,29]])
def bounds(h):
    w=1+1.001*(m-h)/(4.618-m)
    f=lambda w:(2-(h-.618-(d-.618)*w)/2)*(2.999-(h+.618+(d-.618)*w)/2)-w*w/4
    return w,f(w)
if __name__=='__main__':
 for h in [3.4,3.49,3.50,3.51,3.53,3.55,3.6,3.61,3.62]:print(h,bounds(h))
 rng=np.random.default_rng(34)
 best=5
 for i in range(1000):
    v=(1.45-.25*rng.random())*np.exp(1j*rng.random()*6.28) if i%2 else 1+.6j+(rng.random()-.5)+1j*(rng.random()-.5)
    o=least_squares(vals,[3.55,1.49,v.real,v.imag],bounds=([3.49,1.35,-40,-40],[3.63,1.56,40,40]),max_nfev=120)
    if best>o.cost:
        best=o.cost;print(i,o.x,o.cost,o.fun,flush=True)

