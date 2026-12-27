"""Numerical checks of the finite model. No network. Use Python 3 and NumPy."""
from collections import defaultdict
from fractions import Fraction as F
import itertools as it
import math, json, numpy as np
rng=np.random.default_rng(20261227)
def truncate(Q,S,P):
    roles={0:[F(1)]}
    for law in P:
        d=defaultdict(list)
        for q,L in roles.items():
            for e,p in zip(S,law):
                d[q+e].extend(x*p for x in L)
        roles={q:sorted(d[q],reverse=True)[:Q.count(q)] for q in set(Q)}
        yield roles
def norm(roles):return sum(map(sum,roles.values()))
def brute(Q,S,P):
    # Enumerate sets of terminal words and test the number of active prefixes at each step.
    W=list(it.product(range(len(S)), repeat=len(P)))
    w=[math.prod(P[j][v] for j,v in enumerate(u)) for u in W]
    best=0
    for m in range(1,min(len(Q),len(w))+1):
        for J in it.combinations(range(len(w)),m):
            pp=sum(w[j] for j in J)
            if pp<=best:continue
            for i in range(1,len(P)+1):
                prefix={W[j][:i] for j in J}
                charges=[sum(S[v] for v in x) for x in prefix]
                if any(charges.count(y)>Q.count(y)for y in set(charges)):break
            else:best=pp
    return best
def two(Q):
    # Same unitary on the two fresh inputs. Complete the given partial permutation sector by sector.
    gamma=list(it.product((-1,0,1),range(len(Q))))
    f={}
    for s,target in [(1,0),(-1,1)]:
        if s in Q:
            j=Q.index(s)
            f[s,0]=(0,j)
            f[-s,j]=(0,target)
    a=lambda z:z[0]+Q[z[1]]
    for x in gamma:
        if x not in f:f[x]=next(y for y in gamma if y not in f.values() and a(y)==a(x))
    assert len(set(f.values()))==len(gamma) and all(a(x)==a(y)for x,y in f.items())
    t=0
    for s in (-1,1):
        h,j=f[s,0]
        m,l=f[-s,j]
        t+=int(h==m==0)
    return F(t,2)
def challenge(Q,S,P):
    # Scramble the logical qubit, syndrome and memory with sampled unitaries inside each total energy.
    # Check all upper partial sums, including the trace.
    k=2
    dim=len(Q)
    charges=sorted(set(S+[0]))
    basis=list(it.product(charges,range(k),range(dim)))
    A=np.diag([1]+[0]*(dim-1)).astype(complex)
    n=0
    for law,top in zip(P,truncate(Q,S,P)):
        Anew=np.zeros_like(A)
        for q in sorted(set(Q)):
            sub=[x for x in basis if x[0]+Q[x[2]]==q]
            idx=[j for j,x in enumerate(Q) if x==q]
            z=rng.normal(size=(len(sub),len(sub)))+1j*rng.normal(size=(len(sub),len(sub)))
            U=np.linalg.qr(z)[0]
            rho=np.array([[A[m,l]*float(law[S.index(s)])/k if s==t and i==j and s in S else 0
                    for t,j,l in sub] for s,i,m in sub])
            B=U@rho@U.conj().T
            for i in range(k):
                ids=[sub.index((0,i,m))for m in idx]
                Anew[np.ix_(idx,idx)]+=B[np.ix_(ids,ids)]
            ev=np.linalg.eigvalsh(Anew[np.ix_(idx,idx)])[::-1]
            cap=np.array([float(w)for w in top[q]]+[0.]*(len(idx)-len(top[q])))
            assert max(np.cumsum(ev-cap))<1e-10
            n+=len(idx)
        A=Anew
    return n
def main():
    S=[-1,1]
    samples=[[0,0,2,2],[0,0,1,2],[0,0,1,-1]]
    rows=[];tests=0;ky=0
    for j,Q in enumerate(samples):
        assert two(Q)==F(j,2)
        r=list(truncate(Q,S,[[F(1,2)]*2]*2))[-1]
        assert norm(r)==[0,F(1,2),F(1,2)][j]
        rows.append([Q,str(two(Q)),str(norm(r))])
    for n in (1,2,3):
        for a,b,c in it.combinations_with_replacement(range(-2,3),3):
            Q=[0,a,b,c]
            for weights in [(2,3,7),(4,4,4),(1,5,8)]:
                P=[[F(v,10),1-F(v,10)]for v in weights[:n]]
                r=list(truncate(Q,S,P))[-1]
                assert norm(r)==brute(Q,S,P)
                tests+=1
                ky+=challenge(Q,S,P)
    for n in (2,3,4):
        for Q in [[0],[0,0],[0,-1,0,1],[0,0,0,0,1]]:
            ky+=challenge(Q,[-1,0,1],[[F(1,8),F(1,4),F(5,8)]]*n)
    print(json.dumps(dict(correlated_then_iid=rows,trees=tests,partial_sums=ky),indent=2))
if __name__=='__main__':main()
