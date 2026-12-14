import predict
fun=predict.l
exec(open('tmp/exploration/test_res.py',encoding='utf-8-sig').read().split('for n in')[0])
print("p, k, model value, margin vs zero response")
for p in range(1,17):
   q=p/2
   A=5.332;U,V=np.hypot([A,u*A],q)
   k=((V-U)**2-4*q*q)/A**2
   zz=(1-np.sqrt(1-k/den))/(1+np.sqrt(1-k/den))
   print(q,round(k,3),round(fun(k),4), np.round([(abs(get(zz,3,l)/coef(zz,3))-abs(fun(k)))*np.sqrt(u/(U*V))*A for l in [.144,.16,.17,.18,.19,.195]],5))


