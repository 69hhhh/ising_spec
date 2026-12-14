from tilt3 import *
w=np.array(FC,float).reshape(-1)
for e in np.arange(10.458,20,.35):
    raw=max(basis(e)@w)*np.exp(-1.25*1.85)
    print(round(e,2),H(e),raw*np.exp(2.75*(e-10.5))*H(e),raw*H(e))
print(late(.137,32))
