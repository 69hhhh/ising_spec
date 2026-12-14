def sharper_A():
    need(min(i for i,j,k in bands())>=53238)
    c,lo,T,u=map(a,['5.35','5.3238','1.4','.35'])
    y,s=exp(-u*a('5.322')),exp(-u*a('8.33'))
    J=a('.004954')-a('.138')**2/c
    mx=40*exp(-40*T)*y*s
    for i in range(4305,20000):
        x=a(i)/500
        z=exp(-u*(i+1)/500)
        mx=mx.max(x*exp(-T*x)*(y-z)*(s-z))
    cost=J*mx+a('3.81e-12')*(1+y)*(1+s)
    sig=a('.138')**2*exp(-T*c)*(y-exp(-u*lo))*(exp(-u*c)-s)
    print('A test: cost / signal',cost/sig)
    need(cost<a('.57')*sig)

def visibility():
    # Check the lower bound for the squared projection onto masses >=B.
    d=(a('5.34')**2-a('5.322')**2)/(a('8.49')**2-a('5.322')**2)
    need(d<a('.0044') and a('.0044')/a('.9956')<a('.067')**2)
    need(1-a('.9716')**2-a('.1961')**2<a('.01754')<a('.133')**2)
    val=arb(1)
    for i in range(670):
        t,v=a(i)/10000,a(i+1)/10000
        h=(a('.0044')*(1+t*t)-t*t).max(arb(0))
        z=(a('.1961')-a('.9717')*v)**2/(1+v**2)
        val=val.min(z/(z+a('.01754')+h+a('.266')*h.sqrt()))
    print('Visible projection lower bound in hidden-shell test',val)
    need(val>a('.4108'))

def transfer():
    from fractions import Fraction as F
    need(F('8.33')/F('5.34')>F('1.559') and F('8.645')/F('5.322')<F('1.625'))
    for m,r,k in [('1','1.77','.843'),('1.625','1.07','.874')]:
        m,r,k=map(F,[m,r,k])
        for l,b,z in [('2','.35',F(1)),('3.15','1.5',min(r,F('4.725')/F('2.75')))]:
            l,b=F(l),F(b)
            need((l-b*z)**2-m*m-r*r/4+z*z/2>F('.02'))
        need((F('1.625') if m==1 else F(1))**2<k*r*r)
    print('Transfer disk constants passed.')

