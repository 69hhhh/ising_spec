from af_known import *
def four(i):
    # AAAY; Q(t)= t^3-b t^2+d t-w, w=v T, d=(M v-Y^2)T
    import af_known as ref
    ref.F=r(8)
    def cube0(v):
        h=ref.cube(i,v)
        for j in [7,11,13]:
            if not h[j]:h[j]=[O]
            h[j][0]+=r(5,j)-r(8,j)
        return h
    H=[cube0(k*E) for k in range(82)]
    R=[]
    for j in [11,13]:
        D=3*j+(j//2)*7
        q=interpolate([Syl(h,j) for h in H[:D+1]])
        print('degree',len(q)-1)
        b=nmod_poly([red(a) for a in q],prime)
        R.append(b)
    print(R[0].gcd(R[1]).factor())
    M=r(8);Y=r(i)
    for a in [prod(prod(Y,Y),inv(M)),O]:
        print('exc',red(a),gcd(*list(cube0(a).values())[:2]))
    q=nmod_poly([red(-prod(M,prod(Y,Y))),red((M*M+Y*Y-E)%mod),red(-M)],prime)
    print(q.factor())
if __name__=='__main__':
    four(1)
    four(2)

