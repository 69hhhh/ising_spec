from two_bands import *
vec=json.loads(Path('data/bands.json').read_text())
Y,S,H=read()
r=dec('-.0010805');r11=dec('-.00004324');s11=G[0,ww.index((11,))]/dec('.944')
U=arb_mat(G)
F=arb_mat(Y/t-r*G)
K=arb_mat(S/t**2-2*r*Y/t+r**2*G)
for i in [3,1]:
 v=arb_mat([[q] for q in vec[i]])
 v=v/((v.transpose()*U*v)[0,0].sqrt())
 for k in [1,2,4,5]:
    ix=[i0 for i0,w in enumerate(ww) if set(w)<={7,11} and len(w)<=k]
    V=arb_mat([[int(j==i0) for i0 in ix] for j in range(len(ww))])
    for d in ['.00001','.00005','.0001','.0003','.0008','.003']:
        J=(K+U*arb(d)**2).solve(F)
        N=U-F*J
        p=(V.transpose()*N*V).solve(V.transpose()*N*v)
        u=v-V*p
        w=J*u
        rem=(u.transpose()*N*u)[0,0]
        wnorm=(w.transpose()*U*w)[0,0].sqrt()
        err=(rem-wnorm**2*arb(d)**2).sqrt()
        W=[float(p[j,0]*arb((t*r)**ww[i0].count(7)*(s11*r11)**ww[i0].count(11))) for j,i0 in enumerate(ix)]
        print(i,k,d,*(round(float(a),6) for a in [err,wnorm,err+wnorm*arb('.0003'),sum(W),sum(map(abs,W))]))
