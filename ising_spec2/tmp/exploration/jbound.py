from two_bands import *
vec=json.loads(Path('data/bands.json').read_text())
Y,S,H=read()
r=dec('-.0010805');r11=dec('-.00004324');s11=G[0,ww.index((11,))]/dec('.944')
F=Y/t-r*G
K=S/t**2-2*r*Y/t+r**2*G
for i in [3,2,1]:
 v=Mat([[q] for q in vec[i]])
 norm=(v.transpose()*G*v)[0,0]
 d7=float((v.transpose()*K*v)[0,0]/norm)**.5
 d11=float(Q(json.loads(Path(f'tmp/q11_{i}.json').read_text())[1]))**.5
 m2=float((v.transpose()*H*v)[0,0]*hmax/norm)
 ix=[i0 for i0,w in enumerate(ww) if set(w)<={7,11}]
 V=Mat([[int(j==i0) for i0 in ix] for j in range(len(ww))])
 for d in ['.0001','.0002','.0003','.00055']:
        J=(K+G*dec(d)**2).solve(F)
        N=G-F*J
        p=(V.transpose()*N*V).solve(V.transpose()*N*v)
        u=v-V*p
        w=J*u
        rem=(u.transpose()*N*u)[0,0]
        wnorm=(arb((w.transpose()*G*w)[0,0]/norm)).sqrt()
        err=(arb(rem/norm)-wnorm**2*arb(d)**2).sqrt()
        for lim,t7,t11 in [(12.99,.00030,.000085),(13.05,.00024,.0001),(13.4,.0001,.00004),(13.94,.0001,.00004),(13.94,.00025,.00008)]:
            U=sum(float(abs(arb(p[j,0])/arb(norm).sqrt()))*float(t*(abs(r)+Q(int(1e9*t7),10**9)))**ww[i0].count(7)*float(-s11*(abs(r11)+Q(int(1e9*t11),10**9)))**ww[i0].count(11) for j,i0 in enumerate(ix))
            l=(lim**2-m2)/(lim**2-9.11**2)-((d7/t7)**2+(d11/t11)**2)*(lim**2-28)/(lim**2-9.11**2)
            l=max(l,0)**.5
            lo=max(0,l-float(err)-min(t7,d7/max(.0000001,l))*float(wnorm))
            print(i,d,lim,'wv', round(float(wnorm),3),'err',round(float(err),5),'U', round(U,3),'lower',round(l,4),'weight',round((lo/U)**2,10))
