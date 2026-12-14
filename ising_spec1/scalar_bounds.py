"""Final scalar comparisons using Arb balls. Decimals denote exact inputs."""
from virasoro import need
from flint import arb,ctx
ctx.prec=144
def a(x):return x if isinstance(x,arb) else arb(str(x))
def exp(x):return a(x).exp()
def times():
    e=a('3e-10')
    K=a('.135')**2*exp(-a('5.36')*a('1.65'))-e
    tail=exp(-a('9.4')*a('1.25'))*(a('.005')*a('5.315')*exp(-a('.4')*a('5.315'))+e)
    gap=exp(-a('5.25')*a('.4'))*(K-tail)-exp(-a('5.315')*a('.4'))*(K+e)-e
    need(gap>a('4e-9'))
    T,u=a('.84'),a('.22')
    s,p,q=[exp(-u*a(x)) for x in ['10.5','5.315','8.61']]
    D=exp(-u*a('5.36'))-q
    c,d=a('5.36'),a('8.66')
    A=a('.135')**2*exp(-T*c)*(exp(-u*c)-s)
    B=a('.05')**2*exp(-T*d)*(exp(-u*d)-s)
    need(A>a('4.19e-5') and B>a('8.57e-8'))
    J=a('.005')-a('.135')**2/c-a('.05')**2/d
    m=[40*exp(-40*T)*s*l*l for l in [q,p]]
    for k in range(5270,20000):
        z=a(k)/500
        X=exp(-u*(k+1)/500)
        Y=z*exp(-z*T)*(s-X)
        for j,l in enumerate([q,p]):
            M=Y*(l-X)**2
            m[j]=m[j].max(M)
    ratio=sum((J*m[j]+e*(1+s)*(1+l)**2)/(D*D*v) for j,(l,v) in enumerate([(q,A),(p,B)]))
    need(ratio<a('.768'))
    print('Late time gap',gap,'loss ratio',ratio)
def heat():
    w=2*arb.pi();b=w-5
    bounds=[[5.315,8.61,10.54],[5.40,8.65],[5.67,8.82],[6.09,9.10],[6.63,9.47],[7.27,9.93],[7.98],[8.75],[9.57]]
    for t,B in [(b,'.060'),(a(5),'7.74e-12')]:
        v=sum((1+(i>0))*exp(-t*a(j)) for i,h in enumerate(bounds) for j in h)
        v+=11554*exp(-t*a('9.99'))+2*exp(1/a('.2').sinh()+a('2.51')*t-16*(a('.93')*t-a('.4')))
        need(v<a(B))
        print('Heat trace excess upper',v)
    X=a('8e-12')
    need((10*X)**(w/5)<a('.04')*X and (a('2.1')*X)**(w/5)<a('.005')*X)
    need(-(5*X).log()/5>a('4.78'))
    r=a(16)/15
    v=a('11.05')/(2*9**r)*r*(r-1)*a('8.8')**(r-2)+a('2e-10')
    need(v<a('.005'))
    print('Inverse moment bound',v)
    need((1/a(24)+a('8.1')*a('.08')**2)/a('.08')**r<a('1.39'))
    need((a('11.1')+1/a(24))/9**r<a('1.07'))
    for c,v in [(18,'1.39'),('13.5','1.07')]:need(9*a(v)*(9/a('.07'))**(r-1)<a(c))
    M=4*b**(a(3)/4)/w
    E=exp(-a('4.7')*w)
    I=M*(4*a('1.16')*a('.005')/(1-exp(-a('4.7')*b))+(1+2*E)*w/b*a('1.16')**2*a('2.1'))
    J=24*(a('1.16')*2*a('.005')+a('1.16')**2*a('2.1')*exp(-a('4.7')*(w-a('2.1'))))
    need(I<22 and J<1 and 23*X/(1-10*X)<a('3e-10'))
    print('Thermal factors',I,J)
def overlap():
    k=list(map(a,['.045','.070','.098']))
    t=list(map(a,['.103','.124','.153']))
    L=list(map(a,['.012','.014','.015']))
    c=list(map(a,['2.6','7.9','11.2']))
    m=[a('1.027')*x for x in k]
    d=[a('.93')*25-x for x in c]
    for j,x in enumerate(['.0095','.0130','.0186']):
        need(a(x).sqrt()/(1-m[j])<t[j])
        need(a('.05')*m[j]*a(['.081','.024','.052'][j])<a('.0003'))
    for j,x in [(1,'.1441'),(2,'.05955')]:
        need((a('.07')*25/9+a('2.8'))/(d[0]*d[j]).sqrt()<a('.20'))
        r=a(x)-sum(t[i]*(L[i]+a('.0003')) for i in [0,j])
        r-=t[0]*t[j]*(a('2.8')*m[0]*m[j]+(m[0]+m[j])*a(2).sqrt()/9+a('.2'))
        for i in [0,j]:r/=(1+(m[i]*t[i])**2+t[i]**2/d[i]).sqrt()
        need(r>a('.135' if j==1 else '.050'))
        print('Overlap lower bound',j,r)
if __name__=='__main__':
    times();heat();overlap()

