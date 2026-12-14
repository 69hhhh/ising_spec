
def actual(i):
    Y=r(i)
    h=cube(i,prod(prod(Y,Y),inv(F)))
    check(gcd(h[7],h[11])==[E])
    check(val(r(5,11))<0 and val(r(i,11))>0 and val(F)>1+val(Y))
    count=0
    for j,n in sorted(Counter(candidates(i)).items()):
        v=prod(Y,z(j))
        h=cube(i,v)
        G=gcd(gcd(h[7],h[11]),h[13])
        check(len(G)==n+1)
        for k in range(60):
            t=prod(z(k),inv(Y))
            if rem(G,[-t,E]):continue
            G=quotient(G,[-t,E])
            c=[-prod(v,t),prod((F*v-Y*Y)%mod,t),v-F,E]
            for l in range(60):
                while len(c)>1 and not rem(c,[-z(l),E]):
                    c=quotient(c,[-z(l),E])
            check(c==[E])
            count+=1
        check(G==[E])
    print('AAY',i,'all',count,'remaining triples lie on unit circle')
if __name__=='__main__':
    for i in (1,2):actual(i)

