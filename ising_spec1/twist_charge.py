"""Consequences of the twisted trace. All sign checks use rational arithmetic."""
from shell_charge import matrices, integral_trial, charge, check, R
from mixed_poles import S,X,Y,rectangle,bernstein,f,g
def overlaps():
    H,_=matrices(24)
    Q,T=charge(24)
    def dot(u,v):return (u.T*H*v)[0]
    e=S.eye(H.rows)[:,:1]
    trial=[]
    for x,lo,hi in [('.72478146','.9716','.9717'),('-.01542786','.1961','.1962')]:
        r=R(x)
        v=integral_trial(T-2*r*Q+r*r*H,H[:,:1])
        trial.append(v)
        t=dot(e,v)
        z=dot(e,e)*dot(v,v)
        check(t>0 and R(lo)**2*z<t**2<R(hi)**2*z)
        print('Overlap',float(t**2/z)**.5,flush=True)
    v,w=trial
    check(dot(v,w)**2<R('1e-8')**2*dot(v,v)*dot(w,w))
    print('Mutual inner product below 1e-8',flush=True)

def consequences():
    l,L,m,t,u=map(R,['5.32729','5.33658','8.583','9.11','8.63702'])
    ra,rb=map(R,['.72478146','-.01542786'])
    e=R('1.04e-11')
    p=(m*m-L*L)/(m*m-l*l)
    q=(t*t-R('8.63701')**2-e*(t*t-l*l))/(t*t-m*m)
    check(R('8.63701')**2<(1-e)*u*u)
    check(p>R('.99781') and q>R('.9002'))
    check(m/L>R('1.6083') and u/l<R('1.6213'))
    ea,eb=map(R,['.00000148','.00000080'])
    check((ea-R('.000000013'))**2*p>R('.00003123')**2*(1-p))
    check((eb-R('.000000006'))**2*q>R('.000002378')**2*(1-q))
    k0,k1=map(R,['.0212850','.02128745'])
    check(k0<(-rb-eb)/(ra+ea)<(-rb+eb)/(ra-ea)<k1)
    def F(x):return -1+7/x**2-14/x**4+7/x**6
    def J(x):return -1/(1-7*x**2+14*x**4-7*x**6)
    check(F(R('1.618029'))<k0<k1<F(R('1.618039')))
    check(J(R('1.618046'))<k0<k1<J(R('1.618023')))
    check(R('.00003123')/(ra-rb-eb)<R('.000043'))
    check(1-R('.9716')**2-R('.1961')**2+2*R('1e-8')<R('.133')**2)
    check(R('.9487')**2<q and 1-q<R('.316')**2)
    lower=R('.1961')*R('.9487')-R('.133')*R('.316')-R('.00005')
    check(lower>0 and lower**2>R('.0207'))
    check(R('.0207')*m**3*8/(675*81)>R('.001915'))
    print('Weight bounds and charges passed.',float(p),float(q),float(lower**2),flush=True)
    for v,sign in [('1.9778',1),('1.993',-1)]:
        z=[sign*c for k in (k0,k1) for c in bernstein((f+k*g).subs(Y,R(v)**2),R('1.6083')**2,R('1.6213')**2)]
        check(min(z)>R('.01'))
        print('Mass ratio polynomial',v,'signed coefficients >',float(min(z))-1e-8)
    j,d=S.symbols('j d')
    for v,sign in [('10.553',1),('10.618',-1)]:
        z=[]
        for k in (k0,k1):
            r=S.cancel(j**6*(f+k*g).subs({X:d/j,Y:R(v)**2/j})).subs({j:X,d:Y})
            z.extend(sign*c for c in rectangle(r,l*l,L*L,m*m,u*u))
        check(min(z)>20000000)
        print('Physical mass polynomial',v,'signed coefficients >',int(min(z)))
    check(R('1.935')*L<R('10.553')<R('10.618')<R('1.994')*l)
if __name__=='__main__':
    consequences()
    overlaps()
    print('All rational checks passed.')

