"""Private numerical cross-check, not an enclosure of the nonlinear solutions.
Python 3 and NumPy. Units G=c=1, c_t (elastic parameter) = 1.
Run: python echo.py > mesures.json
"""
import numpy as np
from math import pi, exp, sinh, cosh, atan, log
import json
K=8*pi
def integ(y,dx):
    return np.r_[0.,np.cumsum((y[1:]+y[:-1])*(dx/2))]
def backward(y,dx):
    return integ(y[::-1],dx)[::-1]
def bump(r,a,b):
    # C-infinity unit-height, support in [a,b]
    u=(r-a)/(b-a)
    v=(u>0)&(u<1)
    y=np.zeros_like(r)
    y[v]=np.exp(4.-1./(u[v]*(1-u[v])))
    return y
def run(n,lam,theta,site,mu=1.,R=14,elastic=1.,extra=0.,mark=1.):
    # mu=None is Einstein. extra shifts the source law, used only for a rival.
    r=np.arange(n*R+1,dtype=float)/n
    step=1/n
    r2=r*r
    inv=np.zeros_like(r)
    inv[1:]=1./r[1:]
    S=bump(r,site,site+.1)
    B=bump(r,.5,1.5)
    norm1=integ(4*pi*r2*S,step)[-1]
    norm2=integ(4*pi*r2*B,step)[-1]
    A=np.zeros_like(r) # m'/r^2
    b=np.zeros_like(r) # (Laplacian - mu^2) eta
    if mu is not None:
        sh=np.sinh(mu*r)
        ex=np.exp(-mu*r)
        ch=np.cosh(mu*r)
    errs=[]
    for it in range(50):
        M=integ(r2*A,step)
        h=1-2*M*inv
        hp=2*M*inv**2 - 2*r*A
        if mu is None:
            v=M*inv/h
            vp=(r*A-M*inv**2)/h**2
            et=etp=U=0.
            F=1.
        else:
            d=integ(r*sh*b,step)
            f=backward(r*ex*b,step)
            et=-(ex*d+sh*f)*inv/mu
            et[0]=-f[0]
            etp=(ex*d-ch*f-et)*inv
            etpp=mu**2*et+b-2*etp*inv
            etpp[0]=(mu**2*et[0]+b[0])/3
            F=1+et
            U=.75*mu**2*et**2
            Up=1.5*mu**2*et*etp
            D=h*(2*F+r*etp)
            Dp=hp*(2*F+r*etp)+h*(3*etp+r*etpp)
            v=(2*F*M*inv-2*h*r*etp-r2*U)/D
            nump=2*etp*M*inv+2*F*(r*A-M*inv**2)-2*(hp*r*etp+h*etp+h*r*etpp)-2*r*U-r2*Up
            vp=(nump-v*Dp)/D
        ratio=np.exp(v/elastic)
        z=r*ratio
        zp=ratio*(1+r*vp/elastic)
        dens=bump(z,site,site+.1)/norm1+theta*bump(z,.5,1.5)/norm2
        if extra:
            dens+=extra*bump(z,.5,1.5)/norm2
        rho=lam*dens*ratio**2*zp*np.sqrt(h)*np.exp(v*v/(2*elastic))
        if mu is None:
            P=K*rho/2
            Q=b
        else:
            P=(K*rho*(2+v)/3+mu**2*et+U-h*v*etp*inv)/(2*F)
            Q=((1-h)*mu**2*et-K*rho*(1-v)/3-(h*v*inv+.5*hp)*etp)/h
        err=float(max(np.max(abs(P-A)),np.max(abs(Q-b))))
        errs.append(err)
        if err<2.e-13*lam:break
        A,b=P,Q
    assert it<49 and min(zp)>.8 and min(h)>.9 and np.min(F)>.9
    nu=integ(v*inv,step)
    # Rebuild enclosed mass from matter and scalar in the Einstein frame.
    if mu is None: F=np.ones_like(r); etp=np.zeros_like(r); U=0.
    t=np.sqrt(F)*r
    g=1+r*etp/(2*F)
    assert np.min(g)>.8
    dr=np.sqrt(F)*g
    sc=.75*h*etp**2/F**3
    mass=integ(.5*t*t*(K*rho/F**2+sc+U/F**2)*dr,step)
    kpr=sc-U/F**2
    inv_t=np.zeros_like(t); inv_t[1:]=1/t[1:]
    u=mass*inv_t
    gr=np.sqrt(1-2*u)
    # 1 - derivative of the optical radius wrt optical length.
    gapE=2*u/(1+gr)+(u+.5*t*t*kpr)/gr
    gapJ=(2*M*inv)/(1+np.sqrt(h))+v*np.sqrt(h)
    rows=[]
    for b0 in [1.25,1.,.875]:
        a,b=np.interp([.75,b0],z,r)
        na,nb=np.interp([a,b],r,nu)
        mask=(r>a)&(r<b)
        rr=np.r_[a,r[mask],b]
        def abint(y):
            yy=np.r_[np.interp(a,r,y),y[mask],np.interp(b,r,y)]
            return float(np.sum((yy[1:]+yy[:-1])*np.diff(rr)*.5))
        scale=np.exp(na-nu)/np.sqrt(h)
        half=abint(scale)
        material=b-a
        qj=abint(scale*gapJ)
        qe=abint(scale*gapE)
        qdata=half-material-b*np.expm1(na-nb)
        rows.append(dict(b0=b0,a=float(a),b=float(b),D=float(nb-na),half=half,
                    qj=qj/lam**2,qe=qe/lam**2,qd=float(qdata)/lam**2))
    return dict(rows=rows,iterations=it+1,residual=err,min_h=float(min(h)),min_zp=float(min(zp)))
def z0coeff(n,site,mu=1.,C=1.,a=.75,b=1.25):
    r=np.arange(4*n+1)/n
    wt=r**2*bump(r,site,site+.1)
    J=float(np.sum(wt[1:]*np.exp(-mu*r[1:])/r[1:])/np.sum(wt))
    ref=integ(r**2*bump(r,.5,1.5),1/n)
    y=r[(r>=a)&(r<=b)]
    S=np.sinh(mu*y)/(mu*y)
    Sp=(np.cosh(mu*y)-S)/y
    I=integ(S*S-1,1/n)[-1]
    M=np.interp(y,r,ref/ref[-1])
    W=2*integ(M/y,1/n)[-1]
    R=J*J*I/6
    D=-J*(S[-1]-S[0])/3
    L=J*(b*b*Sp[-1]-a*a*Sp[0])/(3*C)
    return {nm:float(v) for nm,v in dict(J=J,I=I,W=W,R=R,crit=R/W,
            d=D,gap=L,half=L-b*D).items()}

if __name__=='__main__':
    coeff={site:[z0coeff(8000,site,b=b) for b in [1.25,1.,.875]] for site in [2.,3.]}
    beta=sum(c[0]["crit"] for c in coeff.values())/2
    results=[]
    for n in (1000,2000,4000):
        for lam in (.004,.002,.001):
            for site in (2.,3.):
                for mu in (None,1.):
                    t=run(n,lam,beta*lam,site,mu)
                    for row,c in zip(t["rows"],coeff[site]):
                        target=beta*c["W"]-(c["R"] if mu else 0)
                        row["target"]=target
                        row["D1"]=c["d"] if mu else 0
                        row["half1"]=c["half"] if mu else 0
                    results.append(dict(n=n,lam=lam,site=site,mu=mu,**t))
    variants=[]
    for beta0 in (0.,beta,2*beta,.1/.001):
        for site in (2.,3.):
            for mu in (None,1.):
                t=run(2000,.001,beta0*.001,site,mu)
                variants.append(dict(beta=beta0,site=site,mu=mu,**t))
    print(json.dumps(dict(beta=beta,coeff=coeff,runs=results,variants=variants),indent=2))
