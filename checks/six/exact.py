"""Exact controls. python exact.py > exact.json. Only Python standard library."""
from fractions import Fraction as F
import random,json
from itertools import product
r=random.Random(251225)
def draw():
    return F(r.randint(-20,20),37)
def square(f,z):
    a,b,c=z
    return ((f(c)-f(b))/(c-b)-(f(b)-f(a))/(b-a))/(c-a)
cnt=0
for s,k,i in product((-1,1),range(1,12),range(2,30)):
    u=1+s*F(i,1000); t=1+s*F(k,1000)
    z=[u,t*u,t*t*u]
    Z={};H=draw();A=draw();B=draw()
    def f(x):
        if x not in Z:Z[x]=draw()
        return Z[x]
    def E(x,y):return f(x*y)-f(x)-x*f(y)-x*H
    P=(z[2]-z[1])*(z[2]-z[0])
    assert square(f,z)*P==E(t,z[1])-E(t,z[0])==E(z[1],t)-t*E(z[0],t)
    a,b,c=draw(),draw(),draw()
    def direct(l,m):return l+A+m*B+f(m)
    def split(l,y):
        d=draw();h=draw()
        return d+A+t*h+f(t), (l-d)/t+H-h+y*B+f(y)
    i1,i2=split(b,u)
    j1,j2=split(c,t*u)
    L=j1-i1+t*(j2-i2)+t*(direct(a,u)-direct(b,t*u))
    assert L==c-(1+t)*b+t*a
    # A shift of a single relay by P/t adds one unit of curvature.
    assert (L+t*(P/t)-L)/P==1
    # Four calibrations allow arbitrary triples, including a node equal to one.
    w=[F(1),1+s*F(k,10000),1+s*F(i+20,10000)]
    pivot=w[-1]
    def cal(x):return (E(x,pivot)-E(pivot,x))/(pivot-1)
    assert square(f,w)==square(cal,w)
    # Centre matching and arbitrary unequal spacings.
    a,b,c=w
    t=(c+b)/(a+b)
    p=(c-b)/(b-a)
    P=(c-b)*(c-a)
    def bias(f):
        return (t*(f(c/t)-f(b/t))-p*(f(b)-f(a)))/P
    assert bias(lambda x:x*x)==0
    assert bias(lambda x:x**3)==(((c-b)/t)**2-(b-a)**2)/(4*(c-a))
    cnt+=1

# Scaling illustration. The two norms refer to different instruments.
from math import exp
sweep=[]
for n in (10,100,1000,10000):
    h=1/n
    z=[exp(h*j**.5) for j in (1,2,3)]
    def cost(a,b,c):
        if abs(a-c)<1e-14:return None
        return 2*(1+(c+b)/(a+b)+(c-b)/(b-a))/((c-b)*(c-a))
    a,b,c=z
    weights=[1/((v-z[(i+1)%3])*(v-z[(i+2)%3])) for i,v in enumerate(z)]
    k=2
    four=sum(abs(weights[i]) for i in [0,1])*2/abs(z[k]-1)
    ladder=cost(a,(a*c)**.5,c)
    sweep.append(dict(h=h,four_E=four,six_legs=ladder,scaled_four=h**3*four,scaled_six=h**2*ladder))
print(json.dumps(dict(rational_examples=cnt,estimator_norms=sweep),indent=2))
