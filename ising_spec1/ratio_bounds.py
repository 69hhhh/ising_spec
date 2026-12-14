"""Scalar part of the mass-ratio bounds. Arb plus integer lower Riemann sums."""
from virasoro import need
from flint import arb,ctx
from math import comb,isqrt
ctx.prec=160

def a(x):return x if isinstance(x,arb) else arb(str(x))
def exp(x):return a(x).exp()
w=2*arb.pi()
epsilon=a('4e-12')
def thermal():
    b=a('.7')
    s=w-b
    bounds=[[5.315,8.61,10.54],[5.40,8.65],[5.67,8.82],[6.09,9.10],[6.63,9.47],[7.27,9.93],[7.98],[8.75],[9.57]]
    v=sum((1+(i>0))*exp(-s*a(j)) for i,h in enumerate(bounds) for j in h)
    v+=11554*exp(-s*a('9.99'))+2*exp(1/a('.2').sinh()+a('2.51')*s-16*(a('.93')*s-a('.4')))
    X=a('3.4e-13')
    need(v<X)
    f=a('.04')*a('8e-12')
    for _ in range(3):
        Y=exp(2*s*f/w+2*X)-1
        f=Y**(w/s)
    need(Y<a('7.3e-13') and f<a('2.2e-14') and f/w<a('3.6e-15'))
    Y=a('7.3e-13')
    Z=a('2.2e-14')
    need(Y**(w/s)<Z)
    need(w/b*(1/a(24)+a('.0995'))-a('11.033')*b/w < a('.038'))
    r=a('1.62')
    need(exp(2*w*a('.038'))*(1+a('1e-6'))**2<r)
    need(4*arb.pi()**(a(1)/4)/3*a('1.01')<a('1.8'))
    M=a('1.8')*b**(a(3)/4)
    I=M/w*(4*r*Z/(1-exp(-b*a('4.78')))+r**2*w/b*Y*(1+2*Z))
    J=24*b**(-a(1)/4)*(r*(Z**2+Y*exp(-a('4.78')*(w-a('2.1'))))+r**2*Y*exp(-a('4.78')*(w-a('2.1'))))
    tail=46*5*a('8e-12')**2/(1-a('1e-18'))
    need(I+J+tail<a('3.803e-12') and a('3.803e-12')<epsilon)
    print('Thermal bound',I+J+tail)
    t,u=a('1.75'),a('.34')
    K=a('.138')**2*exp(-a('5.36')*t)-epsilon
    q=exp(-a('5.36')*u)
    U=(a('.004954')-a('.138')**2/a('5.36'))*a('8.61')*exp(-t*a('8.61'))
    need(q-(q*U+(1+q)*epsilon)/K>exp(-a('5.37')*u))
    d=a('2.1')
    need(a('.004954')+d*epsilon+(a('.004954')*a('5.315')*exp(-d*a('5.315'))+epsilon)/a('5.31')<a('.004955'))

def pair():
    x=exp(-a('.165')*a('4.78'))
    r=4*x*(1-x)
    need(r**3<exp(-a('.024')))
    h=a(1)
    C=a('1.5')*exp(a('.000016'))
    for P in [4,8,16,32]:
        h*=sum(comb(6*P,j)*x**j*(1-x)**(6*P-j) for j in range(3*P,6*P+1))
        C+=P*h*exp(a('.000008')*P)/2
    # Use only H_32 and earlier factors for h, and H_P for P>=64.
    v=exp(-a('.023'))
    need(2*v**64<1)
    C+=h*32*v**64/(1-2*v**64)
    need(C<a('3.2') and C*a('3.81e-6')**2<a('4.515e-11'))
    print('Excited-pair loss',C*a('3.81e-6')**2)
    need((1+exp(a('.35')*a('5.5')))**4<3808)
    need(1+2*exp(a('.165')*a('4.78'))<exp(a('1.69')))
    need(exp(a('8')*a('3.6e-15'))*(1+a('3.8e-6'))<exp(a('3.81e-6')))
    need(exp(5*a('3.6e-15'))*(1+a('3.8e-6')*exp(-a('5.315')*a('1.98')))-1<exp(-22))
    need(exp(a('.08')*a('8e-12'))*(1+a('8e-12'))-1<a('4e-11')/5*2)
    need(a('4e-11')<exp(-a('23.9')))
    loss=3808*a('3e-14')/2+3808*a('1e-21')/4
    loss+=3808*4*exp(-a('1.69')*24)*exp(-a('1.71')*4)/(1-exp(-a('1.71')))
    need(loss<a('5.713e-11'))
    print('Axis exchange loss',loss)

def lower_trace():
    # f and product of cutoff functions at integer multiples of 1/1000.
    # Round down to fixed point after certifying each inequality by Arb.
    scale=10**20
    def down(y):
        n=max(0,int(float(y*scale))-10000)
        if n:need(y*scale>n)
        return n
    F=[0]*8551
    B=[0]*8551
    for i in range(4780,8551):
        z=a(i)/1000
        F[i]=down(exp(-a('2.6')*z)*(1-exp(a('.35')*(a('5.5')-z)))**4)
        if i==4780:
            B[i]=scale
            continue
        x=exp(-a('.165')*(z-a('4.78')))
        need(x>a('.5') and x<1)
        r=4*x*(1-x)
        u=r**(3*256)
        b=1-u/(1-u)
        for P in [4,8,16,32,64,128]:
            if r**(3*P)<a('1e-14'):
                b*=1-a('1e-14')
                continue
            term=comb(6*P,3*P)*(x*(1-x))**(3*P)
            prob=a(0)
            ratio=(1-x)/x
            for j in range(3*P,0,-1):
                term=term*j*ratio/(6*P-j+1)
                prob+=term
            b*=1-prob
        B[i]=down(b)
    step=10
    intervals=[]
    for m in range(4780,7700,step):
        total=0
        for p in range(0,8550,step):
            l=isqrt(m*m+p*p)
            r=isqrt((m+step)**2+(p+step)**2)+1
            if r>8550:break
            if l<=5500<=r:continue
            total+=min(F[l],F[r])*B[r]
        intervals.append((m,total))
    for top,g in [(5370,'1.773e-9'),(7700,'6.728e-10')]:
        y=2*step*a(min(v for m,v in intervals if m<top))/(1000*scale**2)
        print('Integral lower bound through',top/1000,y)
        need(y>a(g))
    need(a('1.75e-9')+a('6.5e-10')>a('2.25e-9')+a('4.7e-11')+a('5.8e-11'))

def filters():
    c,d,lo,hi=map(a,['5.36','8.66','5.315','8.61'])
    v1,v2=a('.138'),a('.052')
    J=a('.004954')-v1**2/c
    T,u,v=map(a,['1.32','.38','.35'])
    s=exp(-a('7.7')*v)
    y=exp(-u*a('5.31'))
    z0=40
    m=a(z0)*exp(-z0*T)*y*s
    for j in range(4305,20000):
        z=a(j)/500
        r=a(j+1)/500
        m=m.max(z*exp(-z*T)*(s-exp(-v*r))*(y-exp(-u*r)))
    loss=(J*m+epsilon*(1+s)*(1+y))/(v1**2*exp(-T*c)*(exp(-v*c)-s)*(y-exp(-u*lo)))
    print('m1 filter loss',loss)
    need(loss<a('.719'))
    J-=v2**2/d
    T,u,v,r,z0,M=map(a,['.57','.28','.235','.21','11.87','9.15'])
    s,p,q,Y=exp(-M*v),exp(-u*lo),exp(-u*hi),exp(-r*z0)
    gap=exp(-u*c)-q
    m=[40*exp(-40*T)*s*l*l*Y*Y for l in [q,p]]
    for j in range(5270,20000):
        z=a(j)/500
        h=a(j+1)/500
        X=exp(-u*h)
        Z=exp(-r*z)-Y
        W=exp(-r*h)-Y
        Z=(Z*Z).max(W*W)
        Z*=z*exp(-T*z)*(s-exp(-v*h))
        for i,l in enumerate([q,p]):
            m[i]=m[i].max(Z*(l-X)**2)
    loss=a(0)
    for i,(l,d0,wgt) in enumerate([(q,c,v1),(p,d,v2)]):
        A=wgt**2*exp(-T*d0)*(exp(-v*d0)-s)*(exp(-r*d0)-Y)**2
        loss+=(J*m[i]+epsilon*(1+s)*(1+l)**2*(1+Y)**2)/(A*gap**2)
    print('m2 filter loss',loss)
    need(loss<a('.887'))
    need(a('7.7')/a('5.37')>a('1.43') and M/a('5.31')<a('1.724'))

if __name__=='__main__':
    thermal()
    pair()
    lower_trace()
    filters()



