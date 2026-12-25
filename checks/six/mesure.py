"""Python >=3.10, NumPy. python mesure.py > resultats.json
Synthetic tests on a static medium, not an experiment or rigorous integration.
"""
from modele import run,curve,inverse
import numpy as np
from decimal import Decimal as D, getcontext
import json
getcontext().prec=54
def d(a):return D(str(a))
one=D(1)

class Shot:
    def __init__(self,n,lam,theta,mu,site,c):
        self.site=site
        r,z,nu,h=run(n,lam,theta,site,mu)
        self.r=r;self.nu=nu
        self.a,self.c=np.interp([.75,c],z,r)
        self.na,self.nc=np.interp([self.a,self.c],r,nu)
        self.logz=self.na-self.nc
        self.z=d(self.logz).exp()
        self.R=d(self.a)-d(self.c)*self.z
        self.g=np.exp(self.na-nu)/np.sqrt(h)
        self.L=self.integral(self.a,self.c)
    def integral(self,lo,hi):
        r=self.r; g=self.g; m=(r>lo)&(r<hi)
        xx=np.r_[lo,r[m],hi]
        yy=np.r_[np.interp(lo,r,g),g[m],np.interp(hi,r,g)]
        return d(np.sum(np.diff(xx)*(yy[1:]+yy[:-1])*.5,dtype=np.longdouble))
    def split(self,t):
        mask=(self.r>self.a)&(self.r<self.c)
        loc=np.r_[self.a,self.r[mask],self.c]
        w=self.na-np.interp(loc,self.r,self.nu)-float(t.ln())
        hits=np.flatnonzero(w[1:]*w[:-1]<=0)
        if len(hits)==0:return None
        i=hits[0]; b=loc[i]+(loc[i+1]-loc[i])*w[i]/(w[i]-w[i+1])
        return (b,self.integral(self.a,b),self.integral(b,self.c)/t,
                abs(self.na-np.interp(b,self.r,self.nu)-float(t.ln())),len(hits))

def visit(args,c):
    def make(x):return Shot(*args,x,c)
    left,right=make(2.),make(3.)
    if abs(left.logz)>abs(right.logz):left,right=right,left
    if left.logz*right.logz<=0 or left.z==right.z:return [{'failure':'endpoints'}]
    target=(left.logz+right.logz)/2
    lo,hi=left,right
    m0,m1=lo,hi
    for _ in range(24):
        x=m0.site+(m1.site-m0.site)*(target-m0.logz)/(m1.logz-m0.logz) if m1.logz!=m0.logz else (lo.site+hi.site)/2
        if not min(lo.site,hi.site)<x<max(lo.site,hi.site):x=(lo.site+hi.site)/2
        trial=make(x)
        m0,m1=m1,trial
        if abs(trial.logz-target)<5e-18:break
        if (trial.logz-target)*(lo.logz-target)>0:lo=trial
        else:hi=trial
    best=min((lo,hi,trial),key=lambda u:abs(u.logz-target))
    out=[]
    import sys
    print(args,c,_+1,file=sys.stderr,flush=True)
    for tag,mid in [('log',best),('fixed',make(2.45)),('check',make(2.2))]:
        a,b,g=left,mid,right
        u,v,w=a.z,b.z,g.z
        delta=v-u; e=w-v
        assert e*delta>0
        p=e/delta
        t=(v+w)/(u+v)
        assert t>0
        U=b.split(t); V=g.split(t)
        if U is None or V is None:
            out.append(dict(tag=tag,failure='tap'));continue
        P=e*(w-u)
        R=g.R-(1+p)*b.R+p*a.R
        K=-(g.L-(1+p)*b.L+p*a.L+R)/P
        bare=-(V[1]+t*V[2]-U[1]-t*U[2]+p*(a.L-b.L)+R)/P
        # Same, arbitrary nuisance constants A_a, B_c, A_b, B_b.
        def obs(f,drift=D(0)):
            A,B,h,j=map(d,[.003,.005,.004,.002])
            D1=a.L+A+u*B+f(u)
            D2=b.L+A+v*B+f(v)
            D3=g.L+A+w*B+f(w)
            def leg(Y,z,dh):
                return (Y[1]+A+t*j+f(t), Y[2]+h+dh+z/t*B+f(z/t))
            I,J=leg(U,v,0); M,N=leg(V,w,drift)
            return -(M-I+t*(N-J)+p*(D1-D2)+R)/P,-(D3-D2+p*(D1-D2)+R)/P
        cubic=lambda z:d(.001)+d(.1)*(z-1)+12*(z-1)**2+40*(z-1)**3
        jump=lambda z:d(.001)+abs(z-(u+v)/2)
        quad=lambda z:d(.03)+12*(z-1)**2
        withf,uncorr=obs(cubic)
        slope,un=obs(jump)
        assert abs(obs(quad)[0]-bare)<d('1e-30')
        bound=10*abs((e/t)**2-delta**2)/abs(w-u)
        assert abs(abs(withf-bare)-bound)<d('1e-30')
        assert abs((obs(cubic,P/t)[0]-withf)+1)<d('1e-30')
        theo=d(curve(args[-1],.75,c))
        fit=inverse(float(withf),.75,c)
        # One percent of theoretical curvature. Exact ratios and radii.
        amp=2*(1+t+p)/P
        out.append(dict(tag=tag,site=mid.site,x=[float(z)for z in [u,v,w]],t=float(t),
           p=float(p),minD=float(min(abs(delta),abs(e))),product=float(P),
           label=[float(U[0]),float(V[0])],roots=[int(U[4]),int(V[4])],
           maxlog=float(max(U[3],V[3])),logerror=float(abs(d(mid.logz)-d(target))),
           target=float(theo),K=float(K),tapped=float(bare),splitdiff=float(abs(K-bare)),
           curv=float(withf),uncorr=float(uncorr),jump=float(slope-bare),jump_uncorr=float(un-K),
           fit=fit,rel=abs(fit/args[-1]-1) if fit is not None else None,
           cubic_bound=float(bound),drift_unit=float(P/t),noise_price=float(amp),
           one_pct=float(theo/100/amp)))
    return out

if __name__=="__main__":
    results=[]
    for n,lam in [(1000,.002),(2000,.002),(2000,.001)]:
        for theta in (.001,.1):
            for mu in (.5,1.,2.):
                for c in (1.25,1.):
                    args=(n,lam,theta,mu)
                    new=[dict(n=n,lam=lam,theta=theta,mu=mu,c=c,**v) for v in visit(args,c)]
                    results += new
                    if '--journal' in __import__('sys').argv:
                        with open('calcul.jsonl','a',encoding='utf-8') as fp:
                            print(json.dumps(new,allow_nan=False),file=fp)
    print(json.dumps(results,indent=2,allow_nan=False))
