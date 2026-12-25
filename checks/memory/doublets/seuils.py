"""Borne des erreurs prospectives. Python standard, sans données expérimentales."""
from fractions import Fraction as F
from math import isqrt, comb, log
from json import dumps
import pathlib, sys
sys.dont_write_bytecode=True
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parent.parent))
import verifier as v
D=10**36
def lo(x):
    return F(isqrt(x.numerator*D*D//x.denominator),D)
def hi(x):
    return lo(x)+F(1,D)
def score(a,b,c,d):
    def f(z):
        W=z*(a*a*z+b*b)
        R=a*a+b*b+c*c*z
        l,h=lo(R+2*c*lo(W)),hi(R+2*c*hi(W))
        g=c*(2*a*a*z+b*b)
        dl=(c*c+g/hi(W))/(2*h)-d/(2*lo(1-z))
        dh=(c*c+g/lo(W))/(2*l)-d/(2*hi(1-z))
        return l+d*lo(1-z),h+d*hi(1-z),dl,dh
    x,y=F(0),F(1)
    for i in range(72):
        z=(x+y)/2
        l,h,u,w=f(z)
        if u>0:x=z
        elif w<0:y=z
        else:break
    l,h,u,w=f(x)
    assert u>0 and f(y)[3]<0
    return F(1,2)+l,F(1,2)+h+(y-x)*w
def tail(n,p,k):
    # Scaled weights relative to mode. Both recursions have factors <= 1.
    # Each step loses <1 scaled unit. Sum of errors <(n+1)^2 units,
    # including all omitted terms after an integer weight vanishes.
    A=p.numerator
    B=p.denominator-A
    m=(n+1)*A//(A+B)
    scale=10**62
    total=scale
    part=scale*int(m>=k)
    for step in (1,-1):
        a=scale
        j=m
        while 0<=j+step<=n:
            r,s=((n-j)*A,(j+1)*B) if step==1 else (j*B,(n-j+1)*A)
            assert 0<r<=s
            a=a*r//s
            if a==0:break
            j+=step
            total+=a
            if j>=k:part+=a
    err=(n+1)**2
    return F(part,total+err),F(part+err,total)
def KL(a,b):
    return a*log(a/b)+(1-a)*log((1-a)/(1-b))
def decision(n,k,p0,p1,stop=False):
    a=tail(n,p0,k)
    b=tail(n,1-p1,n-k+1)
    for l,h in [a,b]:
        assert 0<=l<=h<F(1,100)-(F(1,1000) if stop else 0)
        assert h-l<F(1,10**40)
    ret=dict(n=n,k=k,p0=str(p0),p1=str(p1),faux_positif=float(a[1]),faux_negatif=float(b[1]))
    if stop:
        ret.update(E0=(log(1000)+log((1-p0)/(1-p1)))/KL(p0,p1),
                   E1=(log(1000)+log(p1/p0))/KL(p1,p0))
    if n==20:
        for ps,ks,p in [(a,k,p0),(b,n-k+1,1-p1)]:
            prob=sum(comb(n,j)*p**j*(1-p)**(n-j)for j in range(ks,n+1))
            assert ps[0]<=prob<=ps[1]
    return ret
def main():
    a,b,c,d=F(1,10),F(1,5),F(1,10),F(1,20)
    U=score(a,b,c,d)
    L=score(c,d,a,b)
    u=score(F(1,9),F(1,9),F(1,18),F(1,18))
    l=score(F(1,18),F(1,18),F(1,9),F(1,9))
    assert F('.83421510618683')<U[0]<=U[1]<F('.83421510618684')
    assert F('.82206741842608')<L[0]<=L[1]<F('.82206741842609')
    assert u[0]>F('.731710230') and l[1]<F('.730628047')
    r=F('.02')
    B=6*(1-lo(1-r*r)+r*r)
    assert L[1]+B+F('.002')<F('.827668') and U[0]-F('.002')>F('.832215')
    reads=[]
    for x in [.2,.8,.5]:
        y=(.5,x,.5)
        results={}
        for label,S,rows in v.plans(*v.weights(*y,v.m.pi)):
            obs,err,n=v.measure(y,v.m.pi,rows)
            assert err<1.e-10 and abs(obs-.5-S)<1.e-10
            results[label]=obs
        if x==.5:assert abs(results['12']-results['21'])<1.e-12
        else:
            assert abs(results['12']-float((U if x<.5 else L)[0]))<1.e-12
            assert abs(results['21']-float((L if x<.5 else U)[0]))<1.e-12
        reads.append([x,results])
    print(dumps(dict(orientation=reads,borne_B=float(B),tests=[
        decision(19000,16061,F('.838934'),F('.851553')),
        decision(3900000,2851561,F('.730628047'),F('.731710230')),
        decision(22000,18221,F('.822068'),F('.834215'),True),
        decision(160000,132793,F('.827668'),F('.832215'),True),
        decision(20,19,F(2,3),F('.995')),
        decision(20,19,F(2,3)+F('.02'),F('.995'))]),indent=2))
if __name__=='__main__':main()
