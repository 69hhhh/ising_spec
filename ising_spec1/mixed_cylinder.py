"""A mixed three-point coefficient on the w cylinder. Not a plane residue."""
from verify_plane import diag, getHV, schur, np, need, maxeig
from flint import arb,ctx
ctx.prec=144
def a(s):return arb(str(s))
def main():
    H,V=getHV(24,0,24,9)
    e,U=diag(H)
    v=U.T@V@U-1.30*np.eye(len(H))
    # Fix the signs by the vacuum amplitudes.
    oriented=np.sign(v[0,1]*v[0,2])*v[1,2]
    print("Oriented mixed Ritz entry",oriented)
    need(.19765<oriented<.19775)
    need(abs(v[0,1])>.1442 and abs(v[0,2])>.05960)
    need(abs(v[0,1])<.1444 and abs(v[0,2])<.0597 and abs(v[1,2])<.198)
    need(abs(v[1,1]+.31)<.0009 and abs(v[2,2]+.507)<.0009)
    for i,cap in [(1,.174),(2,.303)]:
        norm0=np.linalg.norm(v[3:,i])
        print("high Ritz norm",i,norm0)
        need(norm0<cap)
    # Same Schur and finite matrix error allowances as m2_plane.tex.
    for i,c in [(1,7.9),(2,11.2)]:
        S=schur(24,0,24,c)+.0005*np.eye(len(e))
        R=U.T@S@U
        j=3-i
        r=e-e[i];r[i]=1
        z=v[:,j]/r;z[i]=0
        gn=np.linalg.norm(z)
        z[j]+=1/9
        sn=np.sqrt(z@R@z)
        print('i, ||G V||, linear bound',i,gn,sn)
        need(gn<[0,.16095,.11845][i] and sn<[0,.00785,.03185][i])
        need(R[i,i]<[0,.01295,.0185][i] and maxeig(R)<1.96)
    u=[a('.103'),a('.124'),a('.153')]
    c=[a('2.6'),a('7.9'),a('11.2')]
    k=[a('.045'),a('.070'),a('.098')]
    delta=[a('1.027')*t*x for t,x in zip(u,k)]
    w=[a('.93')*25-z for z in c]
    norm=[(1+d*d+t*t/r).sqrt() for d,t,r in zip(delta,u,w)]
    def err(i,j,A,B,C,D):
        def lin(l,r,s):
            return u[l]*(a(s)+a('.05')*a('1.027')*k[l]*a(r))
        ll=a('2.8')*delta[i]*delta[j]
        lh=a('2').sqrt()*(delta[i]*u[j]+delta[j]*u[i])/9
        hh=u[i]*u[j]*(a('.07')*25/9+a('2.8'))/(w[i]*w[j]).sqrt()
        val=lin(i,A,B)+lin(j,C,D)+ll+lh+hh
        print('i,j,total additive error, normalization',i,j,val,norm[i]*norm[j])
        return val
    e01=err(0,1,'.081','.012','.024','.014')
    e02=err(0,2,'.081','.012','.052','.015')
    e12=err(1,2,'.161','.008','.119','.032')
    a1=(a('.1441')-e01)/(norm[0]*norm[1])
    a2=(a('.05955')-e02)/(norm[0]*norm[2])
    v12=(a('.1976')-e12)/(norm[1]*norm[2])
    print('v01,v02,v12 lower bounds',a1,a2,v12)
    print('cylinder coefficient >',a1*a2*v12)
    need(a1>a('.138') and a2>a('.052') and v12>a('.184'))
    need(a1*a2*v12>a('.00132'))
    need(a('.1445')+e01<a('.151') and a('.0598')+e02<a('.068'))
    need(a('.1978')+e12<a('.21'))
    small=[a('.024'),a('.034'),a('.047')]
    for i in range(3):
        need(delta[i]**2+u[i]**2/w[i]<small[i]**2)
    for i in [1,2]:
        yi=[a('.09'),a('.69'),a('1.06')][i]
        errv=(a('.05')/9+yi*small[i]**2).sqrt()
        lo=[0,['.145','.312','.199'],['.060','.199','.509']][i]
        residual=a('.175' if i==1 else '.304')+sum(si*a(l) for si,l in zip(small,lo))
        high=(a('.013') if i==1 else a('.0186')).sqrt()*a('3.5')/9
        bound=errv+residual/(a('10.54')/9+a('.09')).sqrt()+high
        print('Weighted matrix tail',i,bound)
        need(bound<a('.31' if i==1 else '.45'))
    print('Cylinder mixed coefficient checks passed.')
if __name__=='__main__':main()
