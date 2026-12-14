from m8 import *
def rr(i,j):
 return [0,1,2*np.cos(6*j*g),2*np.cos(j*g),4*np.cos(6*j*g)*np.cos(7*j*g),0,4*np.cos(6*j*g)*np.cos(j*g)][i]
S=[1,7,11,13,17,19,23,29]
d1=np.array([rr(4,j)*z(0) for j in S])
d2=np.array([rr(4,j)*z(-2*j) for j in S])
b3=np.array([rr(2,j)*z(27*j) for j in S])
a=np.array([rr(1,j)*z(5*j) for j in S])
G=np.array([rr(6,j) for j in S])
# rest frame q4: angles D1=0,D2=-2,B=27. divide out -i*j. for real masses, derivatives with dg real require imaginary direction. 
A=np.array([d1,d2,b3]).T
C=np.array([rr(2,j)*z(-j) for j in S]);C2=C.conj()
print('A,G',A,np.sum(A,axis=1),G)
print('eigs A',np.linalg.svd(A)[1],np.linalg.svd(np.c_[A,C,C2])[1])
print('conjugate rank',np.linalg.svd(np.c_[A,A.conj()])[1])
# d1 real, A conj share also real G=A.sum. span A, conjA rank4? 
print('rank',np.linalg.svd(np.c_[A,G])[1])
# derivative h(x) of two leg, total g varying; at threshold qi angle 0. 
# A real => b3+d2 real. thus plane R span of d1,G.

