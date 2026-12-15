from fractions import Fraction as F
b=[[F(i) for i in [1,2,3,4,5,1]],[F(i) for i in [1,7,8,9,10,1]]]
for i in range(1,15):
    z=b[i]
    b.append([1]+[(z[j]+z[j-1]*z[j+1])/b[i-1][j] for j in range(1,5)]+[1])
x=lambda k:b[((k//2)*13)%16][1]
y=lambda k:b[((k//2)*13)%16][2]
def c(x,r,k):
    if r<1: return 1
    if r==1:return x(k)
    return x(k-r+1)*c(x,r-1,k+1)-c(x,r-2,k+2)
y1=lambda k:y(k+16)
d=lambda k:y(k+19)*x(k-37)-x(k+9)
for k in range(0,6,2):
    print(k,c(x,5,k),c(y1,3,k),d(k-1)*d(k+1)-1,(c(x,5,k-2)*c(x,5,k)-1)/c(x,4,k-1)/c(y1,2,k-1),d(k-1))
