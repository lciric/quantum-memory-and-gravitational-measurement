"""Independent arithmetic checks on the readings (not an independent field solution).
Run python marge.py > marge.json, after echo.py and trois.py."""
import json
from itertools import combinations
from math import expm1, exp, isclose
from decimal import Decimal as F, getcontext
from trois import curve, inverse
getcontext().prec=60

def dec(v):
    return F(str(v))

def coeff(x,y,order=(0,1,2)):
    a,b,c=sorted(order,key=x.__getitem__)
    i=x[b]-x[a];j=x[c]-x[b]
    assert i*j>0
    return ((y[b]-y[a])/i-(y[c]-y[b])/j)/(i+j)

def distance(x,y):
    # For each triple, distance to all affine nuisance terms in the uniform norm.
    # Return the largest distance and the adversarial line from pairwise inequalities.
    trips=[]
    for ii in combinations(range(len(x)),3):
        a,b,c=sorted(ii,key=x.__getitem__)
        trips.append((abs(coeff(x,y,ii))*(x[b]-x[a])*(x[c]-x[b])/2,ii))
    eps,t=max(trips)
    lo=[];hi=[]
    for i,j in combinations(sorted(range(len(x)),key=x.__getitem__),2):
        lo.append((y[j]-y[i]-2*eps)/(x[j]-x[i]))
        hi.append((y[j]-y[i]+2*eps)/(x[j]-x[i]))
    slope=(max(lo)+min(hi))/2
    z=[v-slope*u for u,v in zip(x,y)]
    intercept=(max(z)+min(z))/2
    assert abs(max(abs(w-intercept) for w in z)-eps)<F('1e-40')
    return eps,t

def row12(d,b0):
    y=d['rows'][b0]
    v=y['raw']
    x=[(-dec(q['D'])).exp()-1 for q in v]
    t=[dec(q['qd']) for q in v]
    e0=coeff(x,t)
    # A and B have fixed delays, regardless of state. Retain them only in the timing test.
    raw=[v+F('.04')+F('.06')*(1+u) for u,v in zip(x,t)]
    assert abs(coeff(x,raw)-e0)<F('1e-34')
    # Not correcting radii
    frozen=[dec(q['half'])+F('.75')-dec(y['b'])*(1+u) for u,q in zip(x,v)]
    # Curvature in a local delay can reproduce/erase a measured coefficient on any finite set.
    wrong=[z+e0*(u-min(x))**2 for u,z in zip(x,t)]
    assert abs(coeff(x,wrong))<F('1e-34')
    C=float(e0)
    est=inverse(C,.75,y["b"])
    eps3,_=distance(x[:3],t[:3])
    eps4,it=distance(x,t)
    if C>0:
        q=[-e0*u*u for u in x]
        ea,ia=distance(x,q)
        eq=e0*max((w-min(x))*(max(x)-w) for w in x)/2
        assert abs(ea-eq)<F('1e-38')
    # Predict reserved fourth Q by a single interpolation, no refit
    a,b,c,f=x
    guess=t[0]+(f-a)*(t[1]-t[0])/(b-a)-e0*(f-a)*(f-b)
    leave_out=[float(distance([z for j,z in enumerate(x)if j!=i],[z for j,z in enumerate(t) if j!=i])[0]) for i in range(4)]
    return dict(b=y['b'],fit=est,C=C,C_theory=y['target'],uncorrected=float(coeff(x,frozen)),
                eps3=float(eps3),eps4=float(eps4),triple=it,worst_one_missing=min(leave_out),
                fourth_error=float(abs(guess-t[3])),fourth_prediction=float(guess),fourth_truth=float(t[3]),
                minspacing=float(min(abs(i-j)for i,j in combinations(x[:3],2))),
                gap=float(max(x)-min(x)),best_possible=float(e0*(max(x)-min(x))**2/8))

if __name__=="__main__":
    with open('trois.json') as f: samples=json.load(f)
    out=[]
    for d in samples:
        y=[row12(d,i) for i in range(3)]
        mu=y[0]['fit']
        for t in y[1:]:
            t['reserved_error']=abs(t['C']/curve(mu,.75,t['b'])-1)
        out.append(dict(n=d['n'],lam=d['lam'],theta=d['theta'],mu=d['mu'],checks=y))
    with open('mesures.json')as f: m=json.load(f)
    signs=[(r[k]-0)*(r['target']-0)>0 for rec in m['runs'] for r in rec['rows'] for k in ('qd','qe','qj')]
    check=dict(nsign=len(signs),passed=sum(signs),total_solutions=len(m['runs'])+len(m['variants'])+4*len(samples))
    print(json.dumps(dict(samples=out,control=check),indent=2))
