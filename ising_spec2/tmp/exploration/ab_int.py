from ab_interpolate import *
from flint import acb
from math import factorial as fac
def avg(N=4096):
    ctx.prec=768
    P,E=polynomials()
    def around(row,c):
        q=row[:]
        for i in range(1,len(row)):
            for j in range(len(row)-i):q[j+1]+=q[j]*c
        return q
    charts=[]
    for j in range(64):
        x=B(2*j+1)/128
        charts.append((x,around(P,x)))
    ctx.prec=136
    Y=B(0)
    for i in range(N):
        t=B.pi()*B(i).union(B(i+1))/N
        x=(t/2).cos();v=x*x
        c0,D=charts[max(0,min(63,int(float(v.mid())*64)))]
        y=at(D,v-c0)
        h=B(675*81)/8*2*B.pi()*u/den*(1-28*v/(den*B("5.32729")**2))/(1-lam*v).sqrt()
        check(y>0)
        Y+=4*x/(B(".96")**2*y*h*N)
    print("integral upper",Y.sqrt().upper().str(12))
    return Y.sqrt().upper()
def get(a=26,b=23):
    p=[z(x*x) for x in (1,u,2*(B.pi()/30).cos(),2*u*(7*B.pi()/30).cos())]
    E=avg()
    scales=[B('.5358'),B('3.1193'),B('2.7895')]
    for i in range(4):
        def fun(y,an):
            H=(1+y)*(1+u*y)
            x=y*y
            q=-(1-y)*(1-u*y)/H
            v=y**(2*a-1)*(1-x)**(b+2)*fac(a+b+1)/fac(a)/fac(b)
            v*=135*u.sqrt()/8/H/((1+u)*d(q,p[-1]))
            if i==3:return -v*E*B('1.04')*H/(2*(1+u))
            t=p[i]
            ds=4*den*(1-t)/(1+t)**3
            return -v*y*(1+t)*d(t,p[-1])/(t*ds*(q-t))*scales[i]
        t=acb.integral(fun,0,1,abs_tol=1e-13,rel_tol=1e-13)
        print(i,t.real.str(11),(t.real/B('5.33544')).str(11))
if __name__=='__main__':get()

