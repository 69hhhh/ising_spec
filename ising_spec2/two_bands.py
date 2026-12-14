"""Small, independently checked integer witnesses. Run this to regenerate bands.json."""
from certificate import *
from flint import arb,arb_mat,ctx
ctx.prec=768
def read():
    d=json.loads(Path('data/seventh.json').read_text())
    A,B=[Mat([[Q(e) for e in row] for row in d[k]]) for k in ("shift","square")]
    check(A==A.transpose() and B==B.transpose())
    for i,v in enumerate(ww):
        if (7,)+v in ww:
            j=ww.index((7,)+v)
            check(all(A[i,k]==G[j,k] and B[i,k]==A[j,k] for k in range(len(ww))))
    w,H=getH(40)
    check(w==ww)
    return A,B,H
t=dec('.72478146')
def tests():
    shift,sq,H=read()
    for r,k,c,lim,spread in [('.0121',700000,'113.47','10.653','.00661'),
                       ('-.0010805',10**8,'165.95','12.883','.000912'),
                       ('-.0010805',10**9,'166.50','12.904','.000290'),
                       ('-.0010805',10**10,'168.84','12.994','.000093')]:
        r,c,lim,spread=map(dec,(r,c,lim,spread))
        K=sq/(t*t)-2*r/t*shift+r*r*G
        yield r,k,c,lim,spread,K,H
def generate():
    vectors=[]
    for r,k,c,lim,spread,K,H in tests():
        P=hmax*H+k*K-c*G
        b=arb_mat(P).solve(arb_mat([[arb(G[j,0])] for j in range(len(ww))]))
        m=max(abs(v).upper() for v in b.entries())
        z=[int((v/m*10**70).mid().floor().unique_fmpz()) for v in b.entries()]
        vectors.append(z)
    Path('data/bands.json').write_text(json.dumps(vectors))
def verify():
    vec=json.loads(Path('data/bands.json').read_text())
    check(len(vec)==4)
    for col,(r,k,c,lim,spread,K,H) in zip(vec,tests()):
        v=Mat([[a] for a in col])
        def form(M):return (v.transpose()*M*v)[0,0]
        norm=form(G)
        check(norm>0 and form(K)>=0 and form(H)>0)
        bound=(hmax*form(H)+k*form(K))/norm
        check(bound<c<lim*lim and lim<=13 and k*spread**2>c-dec('9.11')**2)
        check(k*(dec('.9999')-r)**2>c and k*(-dec('.021')-r)**2>c)
        if r>0:
            check(c<4*a*a and r-spread>0)
        else:
            check(r+spread<0 and 4*a*a+k*(dec('.01562')-r)**2>c)
        print('center',float(r),'coefficient',k,'bound',float(bound),'<',float(c),'mass <',float(lim),'deviation <',float(spread))
    print("All four integer witnesses passed.")
if __name__=='__main__':
    import sys
    if '--generate' in sys.argv:generate()
    verify()

