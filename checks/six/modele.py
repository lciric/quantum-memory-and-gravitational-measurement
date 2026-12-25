"""Private numerical cross-check, not an enclosure of the nonlinear solutions.
Python 3 and NumPy. Units G=c=1, c_t (elastic parameter) = 1.
Same solver as Echo, up to the field output. See mesure.py.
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
    return r,z,nu,h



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
