"""AD mixed three-point transform with a local output of gap d.

All decision tests are certified Arb/Acb enclosures. Units: first mass 1.
The output collapse at an atom involves an additional magnetic overlap.
"""
from flint import arb as A, acb as C, ctx
ctx.prec=192
g=A.pi()/30; B=2*(6*g).cos(); D=2*B*(7*g).cos()
b,c,d=A('1.9999'),A('2.618'),A('2.753')
Q=(-A('.65'), A('.964'))
a=(b+c-d)/2
rules=[7,11,13,17]
bet={s:2*(s*6*g).cos() for s in rules}
def require(test):
    if not test:raise ArithmeticError('failed interval inequality')
def norm(x,y):
    return (x*x+y*y).sqrt()
import time
def test(e,f,k,need=3):
    t=e*e+k*k;v=f*f+k*k
    if not (t>A('.1') and t<A('3.96') and v>A('.5') and v<A('6.84') and k>0): return need
    alpha=C(e,-k).arg();beta=C(f,k).arg()
    a=(t.sqrt()/2).acos()
    j=((v+1-B**2)/(2*v.sqrt())).acos()
    o=((v-1+B**2)/(2*B*v.sqrt())).acos()
    for sign in [-1,1]:
        mask=(3+sign)//2
        if not mask&need:continue
        theta=beta+sign*j;phi=beta-sign*o
        def imag(s):
            return 2*(s*alpha).sin()*(s*a).cos()+(s*theta).sin()+bet[s]*(s*phi).sin()
        if any(0 not in imag(s) for s in rules):
            need^=mask
            continue
        # derivative criterion at four momenta
        z=[C(0,l).exp() for l in (alpha+a,alpha-a,theta,phi)]
        zz=[a**-2 for a in z]
        def row(s):
            col=[a**(s-1) for a in z]
            col[-1]*=bet[s]/B
            return [(col[i]-col[0]) for i in (1,2,3)]
        def cross(x,y):return [x[i-2]*y[i-1]-x[i-1]*y[i-2] for i in range(3)]
        def dot(x,y):return sum(i*j for i,j in zip(x,y))
        A0=[zz[i]-zz[0] for i in (1,2,3)]
        a1=row(7);a2=row(11);a3=row(13)
        if 0 not in dot(cross(A0,a1),a2) or 0 not in dot(cross(A0,a1),a3) or 0 not in dot(cross(A0,a2),a3):need^=mask
    return need
count=0;md=0;tick=time.time()
def rec(box,lv,need):
    global count,md
    count+=1;md=max(lv,md)
    params=[A(j).union(A(k))/den for j,k in zip(box[::2],box[1::2])]
    E,K,h=params; e=E+A('.825')*(h-d); f=h-e;k=K-A('.482')*(h-d)
    if (b-e)*(c-f)>k*k and b>e and c>f:return
    mask=test(e,f,k,need)
    if count%100000==0:print(count,md,[l.str(4) for l in params],round(time.time()-tick,2),flush=True)
    if not mask:return
    if lv>43:
        print('bad',*[l.str(14) for l in params],mask,e,f,k,flush=True);raise RuntimeError
    i=max(range(0,6,2),key=lambda i:box[i+1]-box[i])
    j=(box[i]+box[i+1])//2
    box1=box.copy();box1[i+1]=j;rec(box1,lv+1,mask)
    box2=box.copy();box2[i]=j;rec(box2,lv+1,mask)
den=1000*2**24
rec([x*2**24 for x in [440,515,680,870,2753,4000]],0,3)
print('PASS',count,md,time.time()-tick)


