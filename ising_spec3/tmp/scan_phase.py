"""Test for a non-real third AAZ component, no upper bound on static charges."""
from split_check import mass,w
from collections import Counter
a=w.arb
J=mass[8]
sigs={j:w.val(w.r(8,j)) for j in (7,11,13,17,19,23,29)}
def enclosed(r,z,c):
    d=1-c*c
    def mult(p,q):
        u,v=p;x,y=q
        return u*x-d*v*y,u*y+v*x
    def inv(p,l):
        u,v=p
        return u/l,-v/l
    p=J*c-z*r,-J
    q=J*r*c-z,J*r
    def sq(t):return t*t
    pp=sq(J-z*r)+2*J*z*r*(1-c)
    qq=sq(J*r-z)+2*J*z*r*(1-c)
    if not pp>0:return None
    if qq>0:
        b=J*z
        l=(J*r-z)*(J-z*r)+b*(1+r*r)*(1-c)
        g=b*(1-r*r)
        den=pp*qq
        x=1-4*r*l/den
        y=4*r*g/den
        def power(v,j):
            v2=mult(v,v)
            v4=mult(v2,v2)
            v3=mult(v,v2)
            if j==7:return mult(v4,v3)
            return mult(mult(v4,v4),v3)
        for j in (7,11):
            coeffs=(7,35,21,1) if j==7 else (11,165,462,330,55,1)
            m,n=a(coeffs[0]),a(0)
            for u in coeffs[1:]:
                m,n=mult((m,n),(x,y))
                m+=u
            b1=power((c,a(1)),j)[1]*(2**(j-1))*sigs[j]
            if 0 not in (mult(power(p,j),(m,n))[1]+b1):return j,0
            if 0 not in (mult(power(q,j),(m,n))[1]-b1*r**j):return j,1
        return None
    regs=[]
    e=mult(q,inv(p,pp))
    regs.append((q,(r*e[0],r*e[1]),(a(2),a(0)),q,a(1),r))
    t0,t1=a(0),a(1)
    for j in range(2,14):
        t0,t1=t1,2*c*t1-t0
        for k,(s,b,u,v,sign,g) in enumerate(regs):
            l,m=mult(s,v)
            h,i=mult(b,u)
            v1=l-h,m-i
            if j in sigs and 0 not in (v1[1]-sign*sigs[j]*t1*g**j):
                return (j,k)
            regs[k]=s,b,v,v1,sign,g
    return None

from math import sqrt,cos,pi
def near(box,w=1.0):
    (u,v),(l,h),(b,d)=box
    if b<.96 or d-b>.006:return False
    for y,c in ((3.8911568233,cos(pi/30)),(5.6232076308,cos(pi/30)),(4.574329190,cos(pi/15)),(4.78338611675,cos(pi/15))):
        if max(abs(b-c),abs(d-c))>.003*w:continue
        def R(z):
            x=(y*y+z*z-1)/(2*y*z)
            return x-sqrt(x*x-1)
        if max(abs(u-R(h)),abs(v-R(l)))<.018*w:return True
    return False
def run(top=60,limit=3000000):
    if not __debug__:raise RuntimeError('Requires asserts')
    assert 2*mass[4]-2<a('2.81')
    cnt=Counter()
    stack=[(((0.,1.),(2.435546875,2.8125),(-1.,1.)),0)]
    cost=0
    depth=0
    while stack:
        box,d=stack.pop()
        cost+=1
        depth=max(depth,d)
        if cost%100000==0:print(cost,depth,box,d,len(stack),flush=True)
        if cost>limit or d>=top:raise ValueError(cost,depth,box,d)
        if near(box):continue
        val=enclosed(*(a((u+v)/2,(v-u)/2) for u,v in box))
        if val:
            cnt[val]+=1
            continue
        i=max(range(3),key=lambda j:(box[j][1]-box[j][0])*(1,.25,1)[j])
        u,v=box[i]
        s=(u+v)/2
        for b in ((u,s),(s,v)):stack.append((box[:i]+(b,)+box[i+1:],d+1))
    print(cost,depth,cnt)
if __name__=='__main__':run()
