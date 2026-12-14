"""Independent point checks of the compressed polynomials by direct charge products."""
import ab_bound as a
from flint import arb as B, arb_mat as M,ctx
from certificate import check,json,Path,ww,hmax,G,getH
from math import prod

def compare():
    ctx.prec=768
    coeff=a.polynomials()
    rows=M(json.loads(Path("data/ab.json").read_text()))
    _,H=getH(40)
    total=rows*M(hmax*H-28*G)*rows.transpose()
    denom=sum(total[i,i] for i in range(9))
    cov=a.covariances()
    for k in (1,2,5,12,16,22,29,31):
        v=B(k)/32
        s=1+(1-a.u*a.u)*v/a.den
        roots=[(s+sign*(s*s-4*v/a.den).sqrt())/2 for sign in (1,-1)]
        ans=[B(0),B(0)]
        for x in roots:
            word=[prod(x**j+2*(B.pi()*j/5).cos()*((1-x)/a.u)**j for j in w) for w in ww]
            mat=M([[q*t for q,t in zip(row,word)] for row in rows.tolist()])
            for n,V in enumerate(cov):
                R=mat*V*mat.transpose()
                ans[n]+=sum(R[i,i] for i in range(9))/(2*denom)
        for direct,row in zip(ans,coeff):
            reduced=a.at(row,v)
            check(direct.overlaps(reduced))
            check(abs(direct-reduced)<B('1e-80'))
    print("PASS: direct charge products agree with both moment polynomials at eight interior points.")
if __name__=="__main__":compare()
