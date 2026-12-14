from rt2 import *
src=src.replace("np.linspace(5.32729,5.33617,4)","np.linspace(middle-radius,middle+radius,3)").replace("232,50,tmin","400,200,tmin")
exec(src)
if __name__=='__main__':
 sig((15.74,15.43))
 from try8lp import G1,G2
 for middle,radius in [(5.33544,0.),(5.33544,.00005),(5.33525,.00075),(5.332,.0042)]:
    do(12.91,T=np.arange(1.,3.6,.2),nx=8,dx=.2,eps=.5,cut=15.9,tail=15.34,top=1,save='mct'+str(radius))

