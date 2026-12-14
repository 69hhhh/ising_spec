from fivedecay2 import *
B=2*np.cos(np.pi/5)
def run():
    r=problem(4)
    for n in [10,18]:
     for t in [.01,.5,1,1.5,2,2.5,3,3.5,4,4.75]:
       for a in [t,-t]:
        p=v([n,0,2*a,0]);p[1]=np.array([1.,0])-p[0];p[3]=-np.array([1.,0])-p[2]
        s,t0,u=np.linalg.norm(p[2]+p[[0,1,3]],axis=1)
        c,X=r(p)
        print(n,a,'aa ab',round(s,5),round(t0,5),'gap',round(c,6),X.round(3).tolist(),flush=True)
if __name__=="__main__":run()
