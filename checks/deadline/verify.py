"""Reproducibility check. Python 3 standard library."""
from math import sqrt,sin,cos,asin,pi
from cmath import exp
from collections import Counter
D={i*i%103 for i in range(1,103)}
assert len(D)==51
assert Counter((x-y)%103 for x in D for y in D if x!=y)==Counter({i:25 for i in range(1,103)})
print("Paley",26/2601,"null risk",(1-1/204)**938)
for N in (1,2,3,7,49,50,100,102):
 d=N+1
 theta=asin(1/sqrt(d))
 worst=0
 cols=[(sum(exp(2j*pi*j*k/d) for k in range(N))/sqrt(N*d),exp(2j*pi*j*N/d)/sqrt(d))for j in range(d)]
 for i in range(51):
  a=i*theta/50
  r=sin(theta-a)**2
  e=r/(1+(N-1)*r)
  for j,(u,v) in enumerate(cols):
   hit=abs(cos(a)*u+sin(a)*v)**2+(N-1)*e*abs(cos(a)*v-sin(a)*u)**2
   worst=max(worst,abs((hit if j else 1-hit)-e))
 assert worst<1e-12
 print(N,theta,worst)
