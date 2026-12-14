def audit():
    G=[]
    for tags in [(7,11,13),(7,11,17)]:
        L=linear(tags)
        G=gcd(G,L)
        print(tags,'degree',len(L)-1,'running gcd',len(G)-1)
    T=[O]*9+[E]
    for y in [r(2),r(3),r(4),r(7)-r(4)]:
        T=mul(T,sq([-prod(y,y),E]))
    T=mul(T,sq(mul([-2*E,E],[-E-prod(r(4),r(4)),E])))
    check(G==T)
    print('gcd = t^9 times all six squared factors.')
    check(val(r(2))<arb('1.7') and val(r(7)-r(4))<arb('1.7'))
    check(arb('1.7')<val(r(3))<val(r(4))<val(E+prod(r(4),r(4))).sqrt()<arb('2.753'))
    check(arb('2.753')<val(r(5))<val(r(6))<arb('3.25'))
    print('PASS: 3 possible common zeros on [1.7,3.25], none at r5 or r6.')
if __name__=='__main__':audit()
