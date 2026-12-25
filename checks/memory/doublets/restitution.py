"""Exact checks for the two recovery audits. Import local code only."""
from fractions import Fraction as Q
import itertools as it
import json
from seuils import decision
from math import comb

def admissible(words,m):
    out={}
    for mask in range(1,1<<len(words)):
        S=tuple(j for j in range(len(words)) if mask>>j&1)
        for k in (0,1):
            t=[words[j].count("1")-k for j in S]
            if all(0<=e<len(m) and t.count(e)<=m[e] for e in t):
                out[S]=k
                break
    return out

triples={}
for C in [('00','10','01'),('11','01','10')]:
    for m in ((1,2),(2,1)):
        sets=admissible(C,m)
        size=max(map(len,sets))
        assert size==(3 if (m==(1,2))==(C[0]=='00') else 2)
        assert all(x in sets for x in it.combinations(range(3),2))
        used={S:k for S,k in sets.items()if len(S)==size}
        # Equal maximal subsets, diagonal filters. Each j has s_j=size/3.
        for j in range(3):
            assert sum(Q(3,len(used)*size)for S in used if j in S)==1
        score=sum(Q(size**2*3,len(used)*size*9) for S in used)
        assert score==Q(size,3)
        triples[''.join(C)+'-'+str(m)]=dict(F=str(score),loss={str(S):k for S,k in used.items()})
# KKT for all distributions with positive integer coordinates <=20, both regimes.
counts=[0,0]
for w in it.product(range(1,21),repeat=3):
    a,b,c=sorted([Q(j,sum(w)) for j in w],reverse=True)
    t=b*b+c*c
    if a*a<=t:
        counts[0]+=1
        P=(a,b,c)
        # s_i=2p_i^2 / sum p^2, pair omission weights 1-s_i
        s=[2*p*p/(a*a+t) for p in P]
        assert sum(s)==2 and max(s)<=1
        F=2*(a*a+t)
        for i,j in it.combinations(range(3),2):
            assert P[i]**2/s[i]==P[j]**2/s[j]==F/4
    else:
        counts[1]+=1
        # s_a=1, s_b=b^2/t, s_c=c^2/t. Pair bc inequality is sqrt(t)<=a.
        assert b*b/t+c*c/t==1 and t<a*a
# 12 input states, check E[rho tensor rho] = (I+swap)/12
# off-basis contribution uses complete sums over powers of exp(2*pi*i/3).
for i,j,k,l in it.product(range(3),repeat=4):
    quad=(i*i+j*j-k*k-l*l)%3
    lin=(i+j-k-l)%3
    lhs=int(i==j==k==l)+int((quad,lin)==(0,0))
    rhs=int((i,j)==(k,l))+int((i,j)==(l,k))
    assert lhs==rhs
res=[]
for low in (Q(3,4),Q(77,100)):
    row=decision(27,26,low,Q(199,200))
    exact=lambda p: p**26*(1+26*(1-p))
    assert exact(low)<Q(1,100) and 1-exact(Q(199,200))<Q(1,100)
    for p in (low,Q(199,200)):
        assert exact(p)==sum(comb(27,i)*p**i*(1-p)**(27-i)for i in [26,27])
    res.append(row)
print(json.dumps(dict(triples=triples,weights=counts,design=81,tests=res),indent=2))
