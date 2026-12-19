"""Conditional BB84 estimator stress tests. Not an optical attack simulator or security proof.
Parameters: V10 Table nominal parameters; fixed free dephasing, tau_c/tau=1.
All rates are bits per total emitted gate. Q,T are per intensity and matched basis.
"""
import numpy as np
from scipy.special import xlogy
from scipy.optimize import brentq
MU, NU, DARK, W, FEC = .1, .02, 1e-5, .2, 1.16
INTENSITIES = np.array([MU, NU, 0.])

def h2(p):
    p=np.asarray(p, dtype=float)
    if np.any((p<0)|(p>1)|~np.isfinite(p)): raise ValueError('Invalid entropy argument')
    return -(xlogy(p,p)+xlogy(1-p,1-p))/np.log(2)

def ou_cov(m,x=1.):
    if x<=0 or int(m)!=m or m<0: raise ValueError('Invalid OU parameters')
    edges=np.r_[0,(np.arange(m)+.5)/m if m else [],1.]
    u=np.diff(edges)/x; J=np.diag(2*(u+np.expm1(-u)))
    for i in range(m+1):
        for j in range(i+1,m+1):
            J[i,j]=J[j,i]=(-np.expm1(-u[i]))*(-np.expm1(-u[j]))*np.exp(-(edges[j]-edges[i+1])/x)
    sign=(-1.)**np.arange(m+1)
    return x*x*(sign@J@sign)/2

def phase(m,x=1.): return float(-.5*np.expm1(-.1*ou_cov(m,x)/ou_cov(0,x)))
def eta(L): return .85*10**(-.02*L)
def qfiber(L): return 2/3*min(.005*(1+L/10),.5)
def g(a,L): return -np.expm1(-np.asarray(a)*eta(L))
def multi(a): return -np.expm1(-np.asarray(a))-np.asarray(a)*np.exp(-np.asarray(a))
def xor(a,b): return a*(1-b)+(1-a)*b

def obs(ga, q, p):
    ga=np.asarray(ga); Q=ga+(1-ga)*DARK
    Tz=ga*q+(1-ga)*DARK/2; Tx=ga*xor(q,p)+(1-ga)*DARK/2
    return Q,np.stack([Tz,Tx])

def estimate(Q,T,mu=MU,nu=NU):
    if not (0<nu<mu): raise ValueError('Require 0<nu<mu')
    Q,T=np.asarray(Q,dtype=float),np.asarray(T,dtype=float)
    if Q.shape==(3,): Q=np.tile(Q,(2,1))
    if Q.shape!=(2,3) or T.shape!=(2,3) or not np.all(np.isfinite(Q)) or not np.all(np.isfinite(T)): raise ValueError('Require finite Z,X rows, mu,nu,0 columns')
    if np.any((Q<0)|(Q>1)|(T<0)|(T>Q+1e-14)): raise ValueError('Invalid probability')
    c=(nu/mu)**2; y=np.maximum(0,(np.exp(nu)*Q[:,1]-c*np.exp(mu)*Q[:,0]-(1-c)*Q[:,2])/(nu*(1-nu/mu)))
    num=np.exp(nu)*T[1,1]-T[1,2]
    if num < -1e-14: raise ValueError('Negative exact error numerator')
    raw=max(0.,num)/(nu*y[1]) if y[1]>0 else float('inf')
    eu=min(1.,raw); ez=T[0,0]/Q[0,0] if Q[0,0]>0 else .5
    A=mu*np.exp(-mu)*y[0]; B=FEC*Q[0,0]*h2(ez); S=float(W*(A*(1-h2(min(.5,eu)))-B))
    return dict(Y1Z_L=float(y[0]),Y1X_L=float(y[1]),e1X_U=float(eu),E_mu_Z=float(ez),E_mu_X=float(T[1,0]/Q[1,0]) if Q[1,0]>0 else .5,S=S,R=max(0.,S))

def pns(lam,L=77.,m=0):
    if not 0<=lam<=1: raise ValueError('lambda outside [0,1]')
    s=float(g(MU,L)/multi(MU))
    if not 0<=s<=1: raise ValueError('Infeasible constructed profile')
    genuine=(1-lam)*g(INTENSITIES,L)+lam*s*multi(INTENSITIES)
    Q,T=obs(genuine,qfiber(L),phase(m)); r=estimate(Q,T)
    return dict(lam=lam,L=L,m=m,s=s,Q_mu=float(Q[0]),Q_nu=float(Q[1]),Q_0=float(Q[2]),T_mu_Z=float(T[0,0]),T_mu_X=float(T[1,0]),T_nu_Z=float(T[0,1]),T_nu_X=float(T[1,1]),QBER=float(T[:,0].mean()/Q[0]),Y1_true=DARK+(1-DARK)*(1-lam)*eta(L),**r)

def intercept(f,L=49.,m=0):
    if not 0<=f<=1: raise ValueError('mixture weight outside [0,1]')
    q=xor(qfiber(L),f/4); Q,T=obs(g(INTENSITIES,L),q,phase(m)); r=estimate(Q,T)
    return dict(f=f,L=L,m=m,p_Z=phase(m),q_f=q,Q_mu=float(Q[0]),Q_nu=float(Q[1]),Q_0=float(Q[2]),T_mu_Z=float(T[0,0]),T_mu_X=float(T[1,0]),T_nu_Z=float(T[0,1]),T_nu_X=float(T[1,1]),**r)

def root(m): return brentq(lambda f:intercept(f,m=m)['S'],0.,1.,xtol=1e-14)
