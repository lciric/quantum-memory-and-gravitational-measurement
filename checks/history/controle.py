"""Vérification du texte sur la référence de phase, python standard et NumPy. Aucun accès réseau."""
from fractions import Fraction as F
import json
from itertools import product
from math import log,ceil,sqrt
import numpy as np
def exact():
    t,r,p=F(11,20),F(1,20),F(1,2)
    u=1-(1-t)*p
    b=(1-t)/3
    h=[1-i*b for i in range(4)]
    # Colonnes de V, numérateur sur sqrt(h_k h_{k+1}).
    def num(i,k):
        return 0 if i>k else r**(k-i)*(h[k] if i==k else b)
    G=[[sum(num(i,k)*num(j,k)/(h[k]*h[k+1]) for k in range(3)) for j in range(3)] for i in range(3)]
    D=[1/sum(x) for x in G]
    L=sum(D)/3
    assert u==F(31,40) and L>u
    # Inégalités sans arrondi y compris logarithmes et queues.
    assert (L/u)**100000 > 400**709
    low=400**3*(u/L)**1000
    assert low < F(22,10**12)
    assert 400*(u/L)**300 < F(116,100000)
    assert (u/L)**300 < F(29,10**7)
    a=log(float(L/u));beta=log(400)
    # Contrôles sur une lettre, une référence de deux niveaux.
    prob=.5-sqrt(7)/8
    assert abs(1/3+4/9*sqrt(prob*(1-prob))-.5)<1e-14
    return dict(D=[str(v) for v in D],L=str(L),rapport=str(L/u),c=a/beta,borne_basse_1000=float(low),borne_basse_300=float(400*(u/L)**300),borne_fondamental_300=float((u/L)**300),p_haut_qubit=prob)
def direct():
    # Construction indépendante des comprimés de A par somme sur les signes.
    rng=np.random.default_rng(20261226)
    t,r=11/20,1/20
    om=np.exp(2j*np.pi/3)
    fourier=np.array([[om**(i*j) for j in range(3)]for i in range(3)])/sqrt(3)
    A=[(fourier*np.array([t if x==y else 1 for x in range(3)]))@fourier.conj().T for y in range(3)]
    U=np.linalg.cholesky(A[0].real).T
    V=np.linalg.inv(U)
    B=np.diag([1,1/r,1/r**2])@V@np.diag([1,r,r*r])
    D=1/(B@B.T).sum(axis=1)
    assert np.max(abs(D-np.array([float(F(z)) for z in exact()['D']])))<1e-13
    total=0;worst=1
    for N in range(1,5):
        seq=np.array(list(product(range(3),repeat=N)))
        diag=D[seq].prod(axis=1)
        for charges in [(0,1,2),(0,1,4),(1,3,4),(0,2,7)]:
            E=np.array(charges)[seq].sum(axis=1)
            for y in [np.zeros(N,dtype=int),rng.integers(0,3,size=N)]:
                full=np.array([[1]])
                for i in y:full=np.kron(full,A[i])
                for s in np.unique(E):
                    residual=s-E
                    for mask in [residual>=0,(residual>=0)&(residual!=1)&(residual!=3),(residual>=0)&(rng.random(len(E))<.6)]:
                        if not np.any(mask):continue
                        test=full[np.ix_(mask,mask)]-np.diag(diag[mask]*r**(2*residual[mask]))
                        v=np.linalg.eigvalsh(test)[0]
                        worst=min(worst,float(v));total+=1
                        assert v>=-1e-10
    # Pourquoi écarter les trois charges égales : au moins un vecteur viole (3).
    bad=float(np.linalg.eigvalsh(A[0]-np.diag(D))[0]);assert bad<0
    return dict(blocs=total,valeur_min=worst,rival_degenere=bad)
if __name__=="__main__":
    print(json.dumps(dict(exact=exact(),direct=direct()),indent=2))
