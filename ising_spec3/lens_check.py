"""Polynomial secant certificate and endpoint margins. No analytic input is tested."""
from itertools import combinations, combinations_with_replacement, permutations, product
from higher_cut import p,r,e
from flint import nmod_mat, arb

def check_secants():
    E=[0,3,5,6,8,9,11,14,15,18,20,21,23,24,26,29]
    I=[(i,j) for i in combinations(range(30),3) if i[0]==0
       for j in combinations(E,3) if all(a+b in E for a in i for b in j)
       and tuple(a-j[0] for a in j)>=i]
    # Strip the derivative multiplier j in each signed row.
    V={}
    for m in E:
        j=2*m-29
        V[m]=[e(a,abs(j))*pow(r(a),abs(j),p)*pow(t,j,p)%p
              for a,t in zip([4,4,4,8],[2,3,5,7])]
    basis=list(combinations_with_replacement(range(4),3))
    col={b:i for i,b in enumerate(basis)}
    rows=[]
    for a,b in I:
        row=[0]*len(basis)
        for perm in permutations(range(3)):
            s=(-1)**sum(perm[i]>perm[k] for i,k in combinations(range(3),2))
            v,w,z=[V[a[i]+b[perm[i]]] for i in range(3)]
            for i,j,k in product(range(4),repeat=3):
                row[col[tuple(sorted((i,j,k)))]]+=s*v[i]*w[j]*z[k]
        rows.append([v%p for v in row])
    M=nmod_mat(rows,p)
    print("signed secant cubics",p,len(rows),len(col),M.rank())
    assert M.rank()==20
if __name__=="__main__":
    check_secants()

def check_bounds():
    from windows import r,val
    D,F,H,J=[val(r(i)) for i in (4,5,7,8)]
    a=arb
    g=a.pi()/30
    for n,d,h,v,lam,k,L,z in [
        (a(1),H,4,a("1.030"),a(".535"),a(".003"),a("4.90"),a(1)),
        (D,H,2,D+a(".027"),a("1.93"),a(".090"),a("6.31"),D),
        (D,J,2,D+a(".027"),a("1.04"),a(".019"),a("7.19"),D)]:
        cost=(v-lam)*n*(g*h).cos()+v*lam-n*n
        print("disc",n,d,cost)
        assert cost>k and d+lam+a(".001")<z+a("3.43") and n+d<L
    assert F+a("1.0301")<2+val(r(3))
    assert 2*D+a(".0271")<a("4.84")<3*val(r(2))
    for mu,d,G,L,h,slack in [
        (1+F,H,"3.956","6.32",3,".016"),(2*D,H,"3.956","6.32",1,".055"),
        (2*D,J,"4.809","6.32",1,".011"),(1+F,H,"3.956","6.75",4,".006"),
        (2*D,H,"3.956","6.32",2,".026")]:
        c=(mu+a(G)-a(L))/2
        err=a(G)-c-((d-c)**2+2*d*c*(1-(g*h).cos())).sqrt()
        print("opposite ray",mu,d,L,h,c,err)
        assert c>0 and c<(1 if mu<4 else D) and err>a(slack)
    assert a("3.95")*g.cos()>H
    print("Finite margins only. Analytic extension and spectrum are not tested.")
if __name__=="__main__":
    check_bounds()
