"""Python standard. Rejouer les mesures et comparer leurs scores aux prix des colonnes."""
import math as m, cmath, random, json, itertools
sqrt=m.sqrt
def root(f,l,r):
    for _ in range(75):
        v=(l+r)/2
        if v==l or v==r: break
        if f(v)>0: r=v
        else: l=v
    return (l+r)/2

def weights(p1,p2,p3,theta):
    t=abs(m.sin(theta/2))*sqrt(p1*(1-p1))
    v=t*sqrt(p2*(1-p2))
    w=t*sqrt(p3*(1-p3))
    return v*(1-p3),w*(1-p2),v*p3,w*p2

def checkprice(a,b,c,d,U,V,G,H):
    assert min(U,V,G,H)>0
    assert min(U*V-(a+c)**2/4, (U-b*b/(4*G))*V-c*c/4,
        U*(V-d*d/(4*H))-a*a/4) > -2.e-12

def simple(a,b,c,d):
    # derivative of log of the objective with respect to log h
    def derivative(h):
        x=h*h
        return 1-x*d*d/((x-a*a)*(x-a*a+d*d))-x*b*b/((x-c*c)*(x-c*c+b*b))
    low=a+c
    hi=2*low
    while derivative(hi)<0:hi*=2
    h=low if derivative(low)>=0 else root(derivative,low,hi)
    r=1+d*d/(h*h-a*a)
    s=1+b*b/(h*h-c*c)
    U=h/2*sqrt(s/r)
    V=h/2*sqrt(r/s)
    G=b*b*V/(h*h-c*c)
    H=d*d*U/(h*h-a*a)
    checkprice(a,b,c,d,U,V,G,H)
    b1=2*G/b
    c1=c*b1/(2*V)
    c2=2*H/d
    b2=a*c2/(2*U)
    x,y=1-b1*b1-b2*b2,1-c1*c1-c2*c2
    assert min(x,y)>-1.e-10
    assert abs(U*x-V*y)<1.e-10
    if h>low:
        assert max(abs(x),abs(y))<1.e-10
        x=y=0.
    rows=[(0,False,0,sqrt(max(x,0)),sqrt(max(y,0)),0),
          (0,False,1,b1,c1,0),(1,False,0,b2,c2,1)]
    return U+V+G+H,rows,h>low

def double(a,b,c,d):
    def coeff(z):
        W=sqrt(a*a*z+b*b)
        P=W+c*sqrt(z)
        Q=a*sqrt(1-z)
        return W,P,Q,m.hypot(P,Q)
    def der(z):
        W,P,Q,T=coeff(z)
        return (a*a+d*T/sqrt(1-z))-P*(a*a/W+c/sqrt(z))
    z=root(der,0.,1.)
    W,P,Q,T=coeff(z)
    B=P/T
    U=T/2
    V=B*(a*a/W+c/sqrt(z))/2
    G=b*b*B/(2*W)
    H=d*sqrt(1-z)/2
    checkprice(a,b,c,d,U,V,G,H)
    assert abs(U+V+G+H-(T+2*H))<2.e-9
    rows=[(0,True,1,B,sqrt(z),0),(1,False,0,Q/T,sqrt(1-z),1)]
    return T+2*H,rows

def plans(a,b,c,d):
    L,r,inside=simple(a,b,c,d)
    yield '11',L,r
    T,r=double(a,b,c,d)
    yield '12',T,r
    T,r=double(c,d,a,b)
    yield '21',T,[(1-k,o,w,z,y,x) for k,o,x,y,z,w in r]
    J=m.hypot(a,b)+m.hypot(c,d)
    yield '121',J,[(0,True,1,1,1,1)]
    u=a*a/(a*a+b*b)
    v=c*c/(c*c+d*d)
    y=(1-u)/(1-u*v)
    z=v*y
    yield '22',J,[(0,True,1,sqrt(y),sqrt(z),0),(1,True,0,sqrt(1-y),sqrt(1-z),1)]

def unit(z):
    return z/abs(z)
def arms(P,theta,rows):
    # Each row of the complete measurement on the eight input words.
    # Masked phases are never used to define these bras.
    a,b,c,d=weights(*P,theta)
    w=unit((1-cmath.exp(1j*theta)).conjugate())
    out=[]
    for k,orth,A,B,C,D in rows:
        assert k==0 or not A
        for sign in ([1] if orth else [1,-1]):
            f=1 if orth else 1/sqrt(2)
            X=C if orth else sign*w*C
            def add(coefs):
                out.append({i:f*g for i,g in coefs.items() if abs(g)>0})
            add({0:A})
            add({7:D})
            # Word index uses the binary order i1 i2 i3.
            for center,leaf,side,i,j,l,px,py,omega in [
                (B,X,A,4,2,1,a,b,w),(X,B,D,3,5,6,c,d,w.conjugate())]:
                if not orth:
                    if not side: add({i:center,j:leaf})
                    else:
                        phi=omega*unit(center) if center else omega
                        for sigma in (-1,1):
                            add({i:center/sqrt(2),j:leaf/sqrt(2),l:sigma*phi*side/sqrt(2)})
                else:
                    norm=m.hypot(px*leaf,py*side)
                    if not norm:
                        add({i:center})
                        continue
                    for vec,col,weight in [(leaf,j,px),(side,l,py)]:
                        if not vec:continue
                        for sigma in (-1,1):
                            add({i:center*weight*vec/norm/sqrt(2),col:sigma*omega*vec/sqrt(2)})
    return [row for row in out if row]

def measure(P,theta,rows):
    bras=arms(P,theta,rows)
    assert all(len({i.bit_count() for i in bra})==1 for bra in bras)
    # Check every component of the identity on the whole input, not just the ensemble.
    err=max(abs(sum(row.get(i,0).conjugate()*row.get(j,0) for row in bras)-(i==j))
            for i,j in itertools.product(range(8),repeat=2))
    assert err<1.e-9,err
    total=0.
    for s in itertools.product((-1,1),repeat=3):
        probs=[]
        for h in (0,1):
            amp=[]
            for bits in itertools.product((0,1),repeat=3):
                amp.append(m.prod(s[j]*sqrt(p)*cmath.exp(1j*h*(theta if j else 0))
                         if bits[j] else sqrt(1-p) for j,p in enumerate(P)))
            pp=[abs(sum(v*amp[i] for i,v in row.items()))**2 for row in bras]
            assert abs(sum(pp)-1)<1.e-9
            probs.append(pp)
        total+=sum(max(u,v) for u,v in zip(*probs))/16
    return total,err,len(bras)*16

def run():
    rng=random.Random(831407)
    tests=[(.5,1/3,1/3,m.pi/2),(.5,2/3,2/3,m.pi/2),(.5,.5,.5,m.pi/2),(.5,.02,.83,2.2)]
    tests+=[tuple(rng.uniform(.025,.975)for _ in range(3))+(rng.uniform(.01,2*m.pi-.01),)for i in range(384)]
    cases=[]
    n=inside=0
    err=eps=0.
    for pars in tests:
        a,b,c,d=weights(*pars)
        inside+=simple(a,b,c,d)[2]
        scores={}
        for name,value,rows in plans(a,b,c,d):
            obs,delta,count=measure(pars[:3],pars[3],rows)
            scores[name]=obs
            n+=count
            err=max(err,abs(obs-.5-value))
            eps=max(eps,delta)
        assert scores['11']<=min(scores['12'],scores['21'])+1e-10
        assert scores['121']>=max(scores['12'],scores['21'])-1e-10
        if len(cases)<4:cases.append(dict(pars=pars,scores=scores))
    assert err<2.e-9
    assert abs(cases[0]['scores']['11']-(5+sqrt(5))/10)<1.e-12
    assert abs(cases[0]['scores']['12']-cases[1]['scores']['21'])<1.e-12
    assert cases[0]['scores']['12']>cases[0]['scores']['21']
    assert cases[1]['scores']['12']<cases[1]['scores']['21']
    assert 0<inside<len(tests)
    print(json.dumps(dict(preparations=len(tests),interieurs=inside,lecteurs=5*len(tests),
                        probabilites=n,max_score_error=err,max_identity_error=eps,exemples=cases),indent=2))
if __name__=='__main__':run()
