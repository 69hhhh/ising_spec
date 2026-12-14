from two_bands import *
s11=G[0,ww.index((11,))]/dec('.944')
vec=json.loads(Path('data/bands.json').read_text())
r=dec('-.0010805');r11=dec('-.00004324')
for i in [3,2,1]:
 v=Mat([[q] for q in vec[i]])
 Z=(v.transpose()*G*v)[0,0]
 for k in [1,2,3,4,5,6]:
    ix=[i0 for i0,w in enumerate(ww) if set(w)<={7,11} and len(w)<=k]
    V=Mat([[G[i0,j] for i0 in ix] for j in range(len(ww))])
    p=sub(G,ix).solve(V.transpose()*v)
    C=(p.transpose()*V.transpose()*v)[0,0]
    d=arb(Z).sqrt()
    W=[float(arb(p[j,0]*(t*r)**ww[i0].count(7)*(s11*r11)**ww[i0].count(11))/d) for j,i0 in enumerate(ix)]
    print(i,k,len(ix),float(1-C/Z)**.5,sum(W),sum(map(abs,W)))
    if i==3 and k==5:print([(ww[i0],W[j]) for j,i0 in enumerate(ix)])
