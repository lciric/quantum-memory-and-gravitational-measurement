"""Run from the folder with resultats.json, python verifier.py > controle.json"""
import json
from pathlib import Path
import math
from decimal import Decimal as D,getcontext
from modele import curve
getcontext().prec=60
r=json.loads(Path('resultats.json').read_text(encoding="utf-8-sig"))
assert len(r)==108
G={}
for k in r:
    if 'failure' in k:
        assert k['failure']=='tap' and k['theta']==.001 and k['mu']==2 and k['tag']=='fixed'
        continue
    a,b,c=k['x']
    assert (b-a)*(c-b)>0 and k['fit'] is not None
    assert min(k['roots'])>=1 and .9<k['t']<1.1
    assert abs(k['curv']-k['tapped'])<=k['cubic_bound']+1e-12
    assert abs(abs(k['curv']-k['tapped'])-k['cubic_bound'])<=1e-12
    assert abs(k['curv']-curve(k['fit'],.75,k['c']))<2e-12
    assert .98<k['fit']/k['mu']<1.02
    G[(k['n'],k['lam'],k['theta'],k['mu'],k['tag'],k['c'])]=k
assert len(G)==102
# Without a modulus a single unmatched node can spoil the functional.
# Use an exact rational step, registered independently from the gravity grid.
u=D('1.00001');v=D('1.00002');w=D('1.00004')
t=(v+w)/(u+v);p=(w-v)/(v-u);P=(w-v)*(w-u)
a,b=sorted([u,v/t]);threshold=(a+b)/2
def failure(z):return D('1e-9') if z>threshold else D(0)
def bias(f):
    return -(t*(f(w/t)-f(v/t))-p*(f(v)-f(u)))/P
assert abs(bias(failure))>1
# A non-polynomial response, with independently evaluated derivative ceiling.
def nonpol(z):return (30*(z-1)).exp()/1000
M=27*(30*(max(w/t,v)-1)).exp()
Mbound=M*abs(((w-v)/t)**2-(v-u)**2)/(24*abs(w-u))
assert abs(bias(nonpol)) <= Mbound
# Quadrature cancellation, fit and out-of-setting predictions
out={}
for tag in ['log','fixed','check']:
    rows=[k for k in G.values() if k["tag"]==tag]
    def relpred(pair):
        a,b=pair
        return abs(curve(a['fit'],.75,b['c'])/b['curv']-1)
    pairs=[(k,G[(n,l,h,m,tag,1.)]) for (n,l,h,m,s,c),k in G.items() if s==tag and c==1.25]
    unseen=[(G[(n,l,h,m,'log',1.25)],k) for (n,l,h,m,s,c),k in G.items() if s==tag and c==1.]
    out[tag]=dict(n=len(rows),wrong_sign=sum(k['uncorr']<=0 for k in rows),
           maxrel=max(k['rel'] for k in rows),max_cubic=max(k['cubic_bound'] for k in rows),
           max_quad_gap=max(k['splitdiff']/k['target'] for k in rows),
           noise_range=[op(k['one_pct'] for k in rows) for op in [min,max]],
           max_within=max(map(relpred,pairs)),max_external=max(map(relpred,unseen)))
out['step_shift']=float(bias(failure))
out['non_poly']=[float(bias(nonpol)),float(Mbound)]
print(json.dumps(out,indent=2))
