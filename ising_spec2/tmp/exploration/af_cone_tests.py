
def verify():
    from flint import arb as A,ctx
    from ward_pairs import check
    ctx.prec=136
    g=A.pi()/30
    f=1+2*(2*g).cos()
    b=2*(6*g).cos()
    check(A(F[0])<f<A(F[1]) and A(B0[0])<b<A(B0[1]))
    for j,u,v in zip(jj,cf,cb):
        check(A(float(u-1.e-13))<1+2*(int(j)*2*g).cos()<A(float(u+1.e-13)))
        check(A(float(v-1.e-13))<2*(int(j)*6*g).cos()<A(float(v+1.e-13)))
    check(1+b>A("2.618"))
    check((A(".005")).sinh()>A(.005))
    check((f*f-1).sqrt()<A(2.79) and 3/f-2>A(-.99))
    check((f-2).sqrt()<A(.979) and (f-1-b).sqrt()<A(.6))
    check((1-A(.9)**2).sqrt()<A(.45))
    for i in range(8):
        l,h=(0.,.9) if i<4 else (-.99,.45)
        n,L,D,M=go(.005,2.79,l,h,0.,.6 if i&2 else .979,i,10000000,60)
        print('mode',i,'boxes',n,'depth',D,'remaining',L,'undecided',len(M),flush=True)
        check(L==0 and not len(M))
    print('PASS')
if __name__=='__main__':verify()
