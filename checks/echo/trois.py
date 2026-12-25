"""Reproduce the 3-setting fit and withheld tests. Run python trois.py > trois.json"""
from echo import run
from math import sinh
import json
import numpy as np

def curve(mu,a,b):
    # Positive coefficient series, no need to evaluate the scalar at the source.
    # (sinh u / u)^2 = sum_{n>=0} 2^(2n+1)*u^(2n)/(2n+2)!
    # sinh u / u = sum_{n>=0} u^(2n)/(2n+1)!
    I=J=0.
    c=d=1.
    for n in range(1,55):
        c*=4*mu*mu/((2*n+1)*(2*n+2))
        d*=mu*mu/((2*n)*(2*n+1))
        I+=c*(b**(2*n+1)-a**(2*n+1))/(2*n+1)
        J+=d*(b**(2*n)-a**(2*n))
    return 1.5*I/J**2

def inverse(C,a,b):
    l,u=0.1,5.
    if not curve(l,a,b)>=C>=curve(u,a,b):
        return None
    for _ in range(56):
        x=(l+u)/2
        if curve(x,a,b)>C:l=x
        else:u=x
    return (l+u)/2

def fit(r):
    d,e,f,g=(q["D"] for q in r)
    assert d<e<f and d<g<e
    ret={}
    for k in ("qd","qj","qe"):
        A,B,C,D=(q[k] for q in r)
        coef=((B-A)/(e-d)-(C-B)/(f-e))/(f-d)
        pred=A+(g-d)*(B-A)/(e-d)-coef*(g-d)*(g-e)
        ret[k]=dict(coef=coef,pred=pred,true=D,error=abs(pred-D))
    return ret

def series(n,lam,theta,mu):
    m0=(2.,2.45,3.,2.2)
    s=[run(n,lam,theta,j,mu,R=14) for j in m0]
    rows=[]
    for i,b in enumerate((1.25,1.,.875)):
        rr=[dict(h["rows"][i]) for h in s]
        for t in rr:
            for k in ("qd","qj","qe"):t[k]*=lam**2
        vals=fit(rr)
        for k,r in vals.items():
            r["mu_fit"]=inverse(r["coef"],.75,b)
        target=curve(mu,.75,b)
        rows.append(dict(b=b,target=target,raw=rr,fits=vals))
    for k in ('qd','qj','qe'):
        m=rows[0]['fits'][k]['mu_fit']
        for y in rows[1:]:
            p=curve(m,.75,y["b"]) if m is not None else None
            y['fits'][k]['reserved']=p
            y['fits'][k]['relative_error']=abs(y["fits"][k]["coef"]/p-1) if p else None
    return dict(n=n,lam=lam,theta=theta,mu=mu,rows=rows)

if __name__=="__main__":
    results=[]
    for n,lam in [(1000,.002),(2000,.002),(2000,.001)]:
        for theta in (.001,.1):
            for mu in (.5,1.,2.):
                results.append(series(n,lam,theta,mu))
    print(json.dumps(results,indent=2))
