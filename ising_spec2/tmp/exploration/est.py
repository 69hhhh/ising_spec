from math import sqrt
P=1.55;g=9*P**1.875;t=P**.125
def estimate(d1,d2,h2=.0488,S2=.1586,ex2=.0098,scale=1):
    norm=1;lin=0;y=1
    for w,d,k,m,h,S,c,rr,ev,gm,bb in [(15.29,d1,.215,.107,.0085,.0832,.00038,8.693,-18.16,.0722,5.34),(10.15,d2,.397,.190,h2,S2,ex2,5.34,-13.02,.0614,8.65)]:
        l=1/(1-k/(1-d/5.14));b=1/((1.07*31+31.683-ev+d)/w+k*1.03)
        eps2=d*l*(1/w+(m/(1-d/5.14))**2)*scale
        norm*=sqrt(1+eps2)
        y*=sqrt(d/(9*P**2)+(.09+bb/(9*P))*eps2)
        e=d*c/S-sqrt((d-b*S)*(l*S-d)*(h*h-c*c/S)/S)-d*gm*m/(1-d/5.14)*sqrt(d*l*scale)
        lin+=e
        print('eps',eps2,'d',d,'linear',e,'y',y)
    v=(.1301+lin-t*y)/norm/t
    print('lin, loss, norm,v,transfer',lin,t*y,norm,v,v*P,(v*P-.139)*.0075)
for r in [1,.7,.5]:
    estimate(.0695,.109,scale=r)

