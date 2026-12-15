from pathlib import Path
import importlib.util
import numpy as np
from scipy.special import lambertw
from . import ou

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("tratado_b", ROOT/"scripts/decoy_state.py")
B = importlib.util.module_from_spec(spec)
spec.loader.exec_module(B)

def phase(r, n, fixed=False):
    sigma = ou.sigma_for_free_chi(10, 10 if fixed else 10*r)
    return ou.pz_ou(10, ou.OUNoise(10*r,sigma),n)

def obs(a,L,p):
    eta,z,_ = B.channel(L)
    g = -np.expm1(-a*eta)
    bg = (1-g)*B.DARK
    return g+bg, g*z+bg/2, g*(z+(1-2*z)*p)+bg/2

def model(L,p,mu=.1,nu=.02):

    if np.any(np.asarray(nu)<=0) or np.any(np.asarray(nu)>=np.asarray(mu)):
        raise ValueError("Require 0 < nu < mu")
    qm,tz,txm = obs(mu,L,p)
    qn,_,tx = obs(nu,L,p)
    yl = B.yield_lo(mu,nu,qm,qn,B.DARK)
    den = np.where(yl > 0, nu*yl, np.inf)
    raw = np.where(yl > 0, (np.exp(nu)*tx-B.DARK/2)/den, np.inf)
    eta,z,_=B.channel(L)
    k=np.where(yl > 0, np.exp(nu)*(-np.expm1(-nu*eta))*(1-2*z)/den, np.nan)
    margin=B.PI[0]*B.S*(mu*np.exp(-mu)*yl*(1-B.h(np.minimum(.5,raw)))-B.F*qm*B.h(tz/qm))
    ri=np.maximum(0,1-2*B.h((tz+txm)/(2*qm)))
    return raw,np.maximum(0,margin),margin,ri,k

def thin(z,p):
    a=1-B.h(z+(1-2*z)*p)
    ratio=np.divide(np.e*B.F*B.h(z),a,out=np.full_like(np.asarray(a,dtype=float),np.inf),where=a>0)
    return np.maximum(0,1-lambertw(ratio).real)

def stim_counts(r,n,N,seed):
    from .protocol import build_stim_samplers
    rng=np.random.default_rng(seed)
    p=phase(r,n)
    eta,z,_=B.channel(49)
    samplers=build_stim_samplers(1.5*z,p,seed+100)
    sizes=rng.multinomial(N,np.r_[np.repeat(B.PI*.25,2),.5])[:6].reshape(3,2)
    counts=np.zeros((3,2,3),dtype=int)
    for j,a in enumerate((.1,.02,0)):
        for b in range(2):
            size=sizes[j,b]
            signal=rng.binomial(size,-np.expm1(-a*eta))
            bg=rng.binomial(size-signal,B.DARK)
            first=rng.binomial(signal,.5)
            errors=rng.binomial(bg,.5)
            for bit,number in enumerate((first,signal-first)):
                errors+=np.count_nonzero(samplers[bit,b,b].sample(number)!=bit)
            counts[j,b]=size,signal+bg,errors
    sizes,det,err=counts.transpose(2,0,1)
    if np.any(sizes==0):
        raise ValueError("Empty intensity/basis stratum: plug-in estimate undefined")
    q,t=det/sizes,err/sizes
    yl=B.yield_lo(.1,.02,q[0],q[1],q[2])
    u=B.error_up(.02,t[1,1],t[2,1],yl[1])
    return counts,u,B.rate(.1,yl[0],u,q[0,0],t[0,0]/q[0,0] if q[0,0]>0 else .5)

def blocks(mu,nu,p,N,reps,seed):
    rng=np.random.default_rng(seed)
    sizes=rng.multinomial(N,np.r_[np.repeat(B.PI*.25,2),.5],size=reps)[:,:6].reshape(-1,3,2)
    q,tz,tx=obs(np.array([mu,nu,0]),49,p)
    q=q[:,None]
    t=np.stack((tz,tx),axis=1)
    d=rng.binomial(sizes,q)
    m=rng.binomial(d,t/q)
    ql,qu=B.cp(d,sizes); tl,tu=B.cp(m,sizes)
    yl=B.yield_lo(mu,nu,qu[:,0],ql[:,1],qu[:,2])
    u=B.error_up(nu,tu[:,1,1],tl[:,2,1],yl[:,1])
    ez=np.divide(tu[:,0,0],ql[:,0,0],out=np.ones(reps),where=ql[:,0,0]>0)
    rates=B.rate(mu,yl[:,0],u,qu[:,0,0],np.minimum(.5,ez))
    covered=((ql<=q)&(q<=qu)&(tl<=t)&(t<=tu)).all(axis=(1,2))
    return rates,covered
