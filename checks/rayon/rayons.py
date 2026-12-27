"""Vérification rationnelle indépendante des arrondis de la pièce B."""
from fractions import Fraction as F
import json
x,L,delta,k=F(4,5),F(64),F(3,50),F(709,100000)
v0,v1,vr=F(1,10),F(1,5),F(3,25)
def f(v):return (1-x*x)/2+x*v-v*v/2
def g(v):return v*(1/(x*(x-v))-1)/4
def gp(v):return (1/(x-v)**2-1)/4
def threshold(v):
 y=x-v;z=x*y
 return (x*x+y*y+z-3*z**3)/(4*z*z*(1+3*z))
def margin(v):
 y=x-v
 return (1+x*x)*y+x*(1-3*x*x)-4*delta*x*x*y*(1+3*x*y)
assert margin(v0)>0 and margin(v1)>0
assert all(threshold(v)-gp(v)>delta and threshold(v)-gp(v)<F(1,10) for v in (v0,vr))
assert all((v-v0)*50==int((v-v0)*50) for v in (v0,vr))
assert 0<g(v0)<v0 and 0<gp(v0)-F(1,10) and gp(v1)+F(1,10)<1
assert 1/(2*(x-v1)**3)+F(220,7)<L
assert F(2,3)*F(2,3)+F(1,3)**2==F(5,9)
A=f(v1)-f(v0);s=f(vr)-f(v0)
assert A==F(13,200) and s==F(69,5000)
def frame(n,step):
 lo=2*k*n*step/A
 hi2=L*step/(2*delta*(x-v1))
 return dict(N=n,step=str(step),lo=float(lo),hi=float(hi2)**.5,exact=[str(lo),str(hi2)],exclu=lo**2>=hi2)
def first(step):
 n=1
 while not frame(n,step)['exclu']:n+=1
 return n
assert first(s)==1164 and first(2*s)==823
assert not frame(300,s)['exclu']
assert frame(1200,s)['exclu'] and frame(900,s*2)['exclu']
assert F(36126,10000)<2*k*1200*s/A and F(35024,10000)**2>L*s/(2*delta*(x-v1))
assert F(54189,10000)<2*k*900*2*s/A and F(49532,10000)**2>L*2*s/(2*delta*(x-v1))
print(json.dumps(dict(marges=[str(margin(z)) for z in [v0,v1]],ecarts=[str(threshold(v)-gp(v)) for v in [v0,vr]],premiers_exclus=[first(d) for d in [s,2*s]],essais=[frame(n,u) for n,u in [(1,s),(300,s),(1163,s),(1164,s),(1200,s),(900,s*2)]]),indent=2))
