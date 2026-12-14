from weights7 import *
var=[1,2,3,0,5,1,2,3,4,6,7,1,2,5,4,6,8,3,4,7,8]
def cfg(h,c):
    ctx.prec=210
    rows=[];start=0
    R=M(21,21)
    for j,a in zip(species,[1,15,52,32]):
        b=mass(j);T=(1+b)**2
        T1=T+2*b*(h.cosh()-1)
        pol={i:zend(val(j,i),T1) for i in poles[j]}
        ps=[zend(val(j,i),T1) for i in use[j]]
        for k,(i,q,r0) in enumerate(zip(use[j],ps,c[str(j)])):
            f,g,e,u1,v=[B(t) for t in r0]
            f*=prod(dist(q,p) for m,p in pol.items() if m!=i)
            if i in pol:f/=4*T1*(1-q)/(1+q)**3*(1-q*q)
            if j!=1:f/=q
            rows.append((f*B(a).sqrt()/10,g,e,u1,v))
            for z,x in enumerate(ps[:k+1]):
                R[start+k,start+z]=(1-x*x).sqrt()/(1-x*q)*prod(dist(q,y) for y in ps[:z])
        start+=len(ps)
    return R,rows
def ref(j):
    t=prod((s(j)+s(k))/(s(j)-s(k)) for k in [2,10,12] if k!=j and k!=30-j)
    return t*2*(B.pi()*j/30).tan() if j in (2,12,20) else t
def weight(l,err,base):
    r2,t4,t6,t8,r12,r20=[d*(-l*a+err).exp() for d,a in base]
    G,m,k,N,H=r20.sqrt(),r12.sqrt(),r2.sqrt(),(r2*t4).sqrt(),(r12*t6).sqrt()
    K=(2*B.pi()*8/(675*81)).sqrt()/B.pi()
    b,c,f=u,C,F
    A=[K*s(20)*G,-K*s(12)*m*b*b,s(2)*m/(b.sqrt()*s(14)*t8*G),-B(8)/135,B(1)]
    J=[-K*b.sqrt()*s(24)*m,K*b.sqrt()*s(18)*b*b*H,-B(1),B(1),B(1),B(1)]
    Q=[K*c.sqrt()*s(29)*k,G/k*c.sqrt()*s(21)/s(12)*A[1],-2*c.sqrt()*s(19)*G*k,-m/k*(c/b).sqrt()*s(13)/s(8),2*(c*b).sqrt()*s(11)*m*k,B(1)]
    U=[(f*t4).sqrt()*A[2],G/N*(f/c).sqrt()*s(22)/s(13)*Q[3],2*(f*b).sqrt()*s(20)*G*m*t4.sqrt(),-2*(f*c).sqrt()*s(18)*G*N]
    return A+J+Q+U
def verify(h,c,groups=100,N0=80):
    L,rows=cfg(h,c)
    inv=L.inv()
    base=[(ref(j),s(j)) for j in (2,4,6,8,12,20)]
    def build(l,center):
        r=l/(8*s(10))
        err=B(0, (l*r**4/(1-r*r)).upper()) if not center else B(0)
        w=weight(l,err,base)
        result=M(21,9)
        for i,(f,g,d5,d7,d9) in enumerate(rows):
            eps=B(0,(l*r**4*(abs(d5)+r*r*abs(d7)+r**4*d9/(1-r*r*(2*h).exp()))).upper()) if not center else B(0)
            result[i,var[i]]=w[i]*f*(l*g+eps).exp()
        return result
    def tail(a):return M([r[2:] for r in a.tolist()])
    def block(a):return M([r[:2] for r in a.tolist()])
    best=[B(-1)]*4
    for g in range(groups):
        center=(B(g)+B('.5'))/(25*groups)
        A=(inv*tail(build(center,True))).mid()
        D0=((A.transpose()*A).inv()*A.transpose()).mid()
        W=D0*inv
        for i in range(g*N0,(g+1)*N0):
            l=B(i).union(B(i+1))/(25*groups*N0)
            E=W*build(l,False)
            J=tail(E).inv()
            z=M([J.tolist()[0]])
            R=z*D0
            w0,w1=(-z*block(E)).tolist()[0]
            RR=sum(abs(t).upper()**2 for t in R.tolist()[0]).sqrt()
            hi=-(z*(block(E)*M([[1],[B('.9717')]])))[0,0]+RR
            check(w1>0)
            if i in (0,groups*N0-1):print(i,w0.str(9),w1.str(9),RR.str(9),hi.str(9),flush=True)
            v=i*4//(groups*N0)
            best[v]=max(best[v],hi.upper())
    print([f.str(11) for f in best],flush=True)
    check(max(best)<B('.19360'))
if __name__=='__main__':
    verify(B('2.6'),json.loads(Path("tmp/exploration/r7_2.6.json").read_text()),200,128)


