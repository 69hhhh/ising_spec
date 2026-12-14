from verify_plane import getHV,diag
import numpy as np
from functools import lru_cache
def xx(t,x):
    D=np.hypot(t,x)
    g=9*(D/(2*np.pi))**1.875
    b=(2*np.pi/D)**2*t
    h=(2*np.pi/D)**2*x
    val=0; ab=0
    for p in range(6):
        e=np.linalg.eigvalsh(getHV(12,p,20,g)[0])
        if p==0:e0=e[0];e=e[1:]
        lt=np.sum(np.exp(-b*(e-e0)))*(1+(p>0))
        val+=lt*np.cos(p*h)
        ab+=lt
    return val,ab
def tau(t,x):
    return np.array([xx(a,b) for a,b in zip(t,x)]).T

