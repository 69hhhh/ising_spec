from af_known import *
B=r(2)
def pair(k,j):
    t,q=powerpair(2,2,j)
    a,b=powerpair(1,k,j)
    a,b=sub(t,a),sub(b,q)
    return add(sq(b),mul(a,add(mul(b,t),mul(a,q))))
def triple(m):
    b=prod(m,inv(B))
    p,q=[2*E],[b]
    A=[[3*E],[m],[(m*m)%mod,-2*m]]
    R={}
    for j in range(2,14):
        p,q=q,sub(scale(q,b),p)
        if j>2:A.append(add(sub(scale(A[-1],m),mul(A[-2],[O,m])),mul(A[-3],X)))
        if j in [7,11,13]:R[j]=sub(A[-1],scale(q,r(2,j)))
    return R
def remove(F):
    print('degrees',list(len(f)-1 for f in F))
    n={}
    for i in range(31):
        v=(B**2*(2*E+z(i)+z(-i)))%mod
        while all(not sum((c*v**j for j,c in enumerate(f)),O)%mod for f in F):
            F=[quotient(f,[-v,E]) for f in F]
            n[i]=n.get(i,0)+1
    print('roots',n)
    for f in F: print([len(f),len([a for a in f if a])])
    remgcd(*F)
def main():
    for k in range(1,4):remove([pair(k,j) for j in (7,11)])
    T=[triple(i*E) for i in range(85)]
    W=[]
    for j in [11,13]:
        F=interpolate([Syl(H,j) for H in T[:3*j+(j//2)*7+1]])
        print('F',len(F),[h for h,c in enumerate(F) if c])
        W.append(F)
    remove([f[(len(f)-1)%2::2] for f in W])
if __name__=='__main__':main()
