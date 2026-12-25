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
e=F(1,9)
T=proof(e,e/2)
U=proof(e/2,e)
L=((5+bot(F(5)))/10,(5+top(F(5)))/10)
R={'T':strict_range(T,'0.73171023076606','0.73171023076607'),
   'U':strict_range(U,'0.73062804669485','0.73062804669486'),
   'L':strict_range(L,'0.72360679774997','0.72360679774998')}
def B(r,which=bot):
    return 6*(1-which(1-r*r)+r*r)
assert L[1]+B(F('0.030005'))<T[0] and L[0]+B(F('0.030006'),top)>T[1]
assert U[1]+B(F('0.0109'))<T[0]
R['seuil_egalite_borne']=['0.030005','0.030006']
# Rigorous log(100) < 4.60518 via partial series for exp.
s=t=F(1)
for i in range(1,45):
    t=t*F('4.60518')/i
    s+=t
assert s>100
for v in ['0','0.01','0.02','0.0299']:
    baseline=L[1]+B(F(v))
    gap=T[0]-baseline
    cf=ceil(2*F('4.60518')/(gap*gap))
    R[v]={'robust_null_upper':float(baseline),'alternative':float(T[0]),'cutoff':float((T[0]+baseline)/2),
          'one_sided_1pct_n':cf}
    assert gap>0 and cf>=2*log(100)/float(gap)**2
# The 4 uniformly spaced phases erase exactly charges with nonzero difference <=3.
assert [sum([1,1j,-1,-1j][(k*j)%4] for j in range(4)) for k in range(4)]==[4,0,0,0]
print(json.dumps(R,indent=2))
