from pathlib import Path
src=Path("tmp/exploration/vir8try.py").read_text(encoding="utf-8-sig").split("if __name__")[0]
src=src.replace("for sct in [np.sqrt(sc),sc,np.ones(len(sc))]","for sct in [np.ones(len(sc))]").replace("W[K:]@np.exp(-g*(l[K:]/1e4-tail))","sum(W[(l/1e4>=tail)&(l/1e4<15.78)]*np.exp(-g*(l[(l/1e4>=tail)&(l/1e4<15.78)]/1e4-tail)))+200*np.exp(-g*(17-tail))+2000*np.exp(-g*(21-tail))+9000*np.exp(-g*(23-tail))")
src=src.replace("np.arange(17)*np.pi/16","np.arange(15)*np.pi/14").replace(",17)",",15)").replace("np.arange(pos,16,.065)","np.arange(pos,16,.084)").replace("np.arange(11.,17,.055)","np.arange(11.,17,.069)").replace("time_limit':40","time_limit':150")
exec(src)
if __name__=='__main__':
 for m in [12.91,13.21]:
    for kw in [dict(),dict(eps=.1,Ewidth=.4,top=.3),dict(eps=.04,Ewidth=.3,top=.15,tail=15.6,c0=15.15)]:
        do(m,T=np.arange(.85,3.35,.2),nx=8,dx=.2,save='nt'+str(m)+'_'+str(kw.get('eps',1)),**kw)

