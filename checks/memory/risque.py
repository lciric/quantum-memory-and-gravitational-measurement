"""Conservative one-sided binomial tails for the frozen decision. Decimal upper bounds."""
from decimal import Decimal as D, localcontext, ROUND_CEILING
from math import comb
import json
# p and q are exact terminating decimals summing to one.
def upper(n,k,p,q):
    assert p+q==1 and k>n*p
    with localcontext() as c:
        c.prec=52
        c.rounding=ROUND_CEILING
        # only positive products, sums and quotients (no transcendental calls)
        t=D(comb(n,k))
        for _ in range(k):t*=p
        for _ in range(n-k):t*=q
        s=t
        for i in range(k,n):
            t=t*(n-i)*p/(i+1)/q
            s+=t
    return s
p0,q0=D('0.838934'),D('0.161066')
p1,q1=D('0.851553'),D('0.148447')
n=19000
k=16061
a=upper(n,k,p0,q0)
b=upper(n,n-k+1,q1,p1)
print(json.dumps(dict(n=n,k=k,risk0=str(a),risk1=str(b)),indent=2))
assert max(a,b)<D('.01')
