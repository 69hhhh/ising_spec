from err7 import *
P7=mp.cholesky(G7)**-1
import err7;err7.P7=P7;out=[]
for j,k0 in [(0,6),(1,1),(1,2),(2,1)]:
    a0=np.load(f'tmp/exploration/d6_{k0}_{j}.npz')
    Q=a0['Q'];v0=a0['V'];p=a0['p'];H=a0['H'];K=a0['K']
    y=np.sqrt(abs(np.diag(H)/np.diag(K)))*np.sign(a0['b'])
    z=y*v0
    d=K@z/np.sqrt(z@K@z)
    print(j,k0,'direction',d,'points',p,'cross',d*y, 'sign',np.sign(a0['b']))
    rows=extract(None,Q)
    print('rows',list(map(len,rows)), 'budget',sum(np.linalg.eigvalsh(L0)[np.linalg.eigvalsh(L0)>1.e-7].sum() for L0 in [Q[:n,:n],Q[n:,n:]]))
    out.append(dict(rows=rows,d=[int(round(val*1.e8)) for val in d]))
Path('data/ad6_rows.json').write_text(json.dumps(out))

