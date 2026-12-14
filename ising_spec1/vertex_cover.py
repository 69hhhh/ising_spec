"""Arb cover of the part not controlled by the one-shell causal representation."""
from shell_bounds import a,rng,arb,need
from collections import Counter
b=a('1.998')
tol=a('.01')
def cover():
    # v = cosh(real rapidity), y = cos(imaginary rapidity)
    endpoints=[(a(1),a('1.64')),(a(-1),a('.17')),(a('1.6083'),a('1.6213'))]
    need((b*b-1)*a('1.64')/a('1.6213')>b+1+tol)
    need((b*b-1)/a('1.6213')>b+tol-a('.17'))
    count=Counter()
    # s=m^2, m=R-iI. Use sin(y)^2 when evaluating Re(kappa)^2.
    def test(ends,n):
        v,y,u=(rng(l,r) for l,r in ends)
        gap=y-b+(b*b-1)*v/u
        if gap>tol:
            count['causal']+=1
            return
        t=1+u**2-2*u*v*y
        w=v**2-1
        ss=(t**2+4*(u**2)*w*(1-y**2)).sqrt()
        R=((ss+t)/2).sqrt()
        rho=(1-u**2)*R/(2*ss)
        k2=u**2*(1-y**2)*(v*R+u*w*y/R)**2/ss**2
        if R/2+(rho**2+k2).sqrt()<a('1.997') and R>a('1.70') and ss<10:
            count['euclidean']+=1
            count[n]+=1
            return
        need(n<42)
        j=max(range(3),key=lambda i:float(ends[i][1]-ends[i][0]))
        l,r=ends[j]
        c=(l+r)/2
        test(ends[:j]+[(l,c)]+ends[j+1:],n+1)
        test(ends[:j]+[(c,r)]+ends[j+1:],n+1)
    test(endpoints,0)
    print('cover leaves',count)
    u=rng('1.6083','1.6213')
    need(1+u**2-2*u*rng('.13','.17')<b*b)
    need(b-(b*b-1)/u>a('.13'))
    need(b-(b*b-1)/u+tol<a('.17'))
    # Physical edge: for q real and lambda=-v moving to q=0.
    need(u*(u+a('1.64'))/(u**2+1+2*u*a('1.64')).sqrt()<a('1.8'))
    print('All geometric estimates passed.')
if __name__=='__main__':cover()
