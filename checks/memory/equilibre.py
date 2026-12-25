"""Independent rational bounds, no third party dependencies. No scientific data."""
from fractions import Fraction as F
from math import isqrt, ceil, log
from pathlib import Path
import json
D=10**30
def bot(x):
    assert x>=0
    return F(isqrt(x.numerator*D*D//x.denominator),D)
def top(x):
    return bot(x)+F(1,D)
def gr(a,c,z):
    # b=a and d=c. Squared first radicand R, derivative R'.
    w=z*(a*a*z+a*a)
    l,h=bot(w),top(w)
    r=2*a*a+c*c*z
    lo,hi=bot(r+2*c*l),top(r+2*c*h)
    lower=(c*c+c*(2*a*a*z+a*a)/h)/(2*hi)-c/(2*bot(1-z))
    upper=(c*c+c*(2*a*a*z+a*a)/l)/(2*lo)-c/(2*top(1-z))
    return lo+c*bot(1-z),hi+c*top(1-z),lower,upper
def proof(a,c):
    x,y=F(0),F(1)
    for _ in range(60):
        z=(x+y)/2
        l,h,u,v=gr(a,c,z)
        if u>0:x=z
        elif v<0:y=z
        else:break
    # concavity, positive derivative at x, maximizer in [x,y]
    l,h,u,v=gr(a,c,x)
    assert u>0 and gr(a,c,y)[3]<0
    return F(1,2)+l,F(1,2)+h+(y-x)*v
def strict_range(p,L,H):
    l,h=p
    assert F(L)<l<=h<F(H)
    return [L,H]
def B(r,which=bot):
    return 6*(1-which(1-r*r)+r*r)
# Rigorous log(100) < 4.60518 via partial series for exp.
s=t=F(1)
for i in range(1,45):
    t=t*F('4.60518')/i
    s+=t
assert s>100
# theta = pi, p_i=1/2 exactly.
L=F(5,6)
T=proof(F(1,8),F(1,8))
J=(F(1,2)+bot(F(2))/4,F(1,2)+top(F(2))/4)
R={}
for v in ['0','0.01','0.02','0.0299']:
    for name,q in [('trois',T),('quatre',J)]:
        for delta in [F(0),F('0.002')]:
            baseline=L+B(F(v))+delta
            alt=q[0]-delta
            gap=alt-baseline
            if gap<=0:continue
            R[v+'-'+name+'-'+str(delta)]={'null':float(baseline),'alt':float(alt),'cutoff':float((alt+baseline)/2),
               'n':ceil(2*F('4.60518')/(gap*gap))}
print(json.dumps(R,indent=2))
