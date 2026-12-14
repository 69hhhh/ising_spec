import numpy as np
from bulp import *
from butest import U
from pathlib import Path
def vtest(w):
    L=np.r_[np.arange(5.229,14,.0004),np.arange(14,30,.002),np.arange(30,200,.1)]
    a,b,c=w.reshape(3,-1)@np.exp((8.65-L[None,:])*(T[:,None]-1.25))
    lo=a-abs(b)+c
    lo=np.where(abs(b)<4*c,a-c-b*b/(8*c),lo)
    print('min,max',np.min(lo),L[np.argmin(lo)],(a+abs(b)+abs(c)).max(),np.max(-lo*np.exp(.6*(L-8.65))))
    cost1=3.6e-15*scale*t@w
    cf=smt*scale*w
    print("signed vacuum, tau upper,abs, signed",cost1,-np.minimum(0,cf).sum(),abs(cf).sum(),-cf.sum())
    print("node costs:",cf.reshape(3,-1).sum(0))
    print("initial params",w.reshape(3,-1))
if __name__=='__main__':
    k=np.load('tmp/exploration/op10.68_14.1_14.12_0.35.npz')
    vtest(k['w'])
    for P,s in [(16,1.25),(64,1.50),(1024,1.75),(2048,1.75),(2048,1.90)]:
        print(P,s,[U(P,i,10.458,s) for i in (0,2)])
    p,k,l,u=np.loadtxt('data/virial_levels.txt').T
    for s in [1.25,4]:
        print('tail',s,np.sum((2-(p==0))[47:]*np.exp(-s*(l[47:]/1.e4-12))))
