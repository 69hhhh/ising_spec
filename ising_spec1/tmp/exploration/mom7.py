from shell_charge import *
import time
def norm(n,v):
    z=(v.T*v)[0]
    for k in range(n):
        v=L(n-k,1)*v/(k+1)
        z+=(v.T*v)[0]
    return z
def measure(n=4):
    w=S.Matrix([[1]])
    m=[S.Integer(1)]
    for j in range(n):
        mem=time.time()
        d=2+j*7
        u=-residue(d)*w/128
        b=w
        for i in range(7):b=L(d+i,-1)*b
        k=R(factorial(3),factorial(2*d+13))
        e=norm(d+7,u)*k
        f=(norm(d+7,u+b)*k-e-m[-1])/2
        m.extend([f,e])
        w=u
        print(j+1,len(w),time.time()-mem,float(f),float(e),flush=True)
        open('tmp/exploration/chmom7.txt','w').write('\n'.join(map(str,m)))
    return m
if __name__=='__main__':measure()
