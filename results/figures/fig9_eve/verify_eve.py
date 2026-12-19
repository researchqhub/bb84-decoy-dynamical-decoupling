"""Independent checks of estimator stress tests; not a security proof."""
from pathlib import Path
import json, numpy as np
from scipy.special import factorial
from scipy.stats import beta
from scipy.optimize import brentq
from model import *
D=Path(__file__).resolve().parent/'data'; D.mkdir(exist_ok=True)
n=np.arange(60); P=np.exp(-INTENSITIES[:,None])*INTENSITIES[:,None]**n/factorial(n)
# Independent photon-resolved sums, including the vacuum and single-photon dark counts.
err=[]; margins=[]; sigerr=[]
for lam in np.linspace(0,1,201):
    r=pns(float(lam)); gn=(1-lam)*(1-(1-eta(77))**n)+lam*r['s']*(n>=2)
    yn=gn+(1-gn)*DARK
    tn=np.array([gn*b+(1-gn)*DARK/2 for b in [qfiber(77),xor(qfiber(77),phase(0))]])
    Q=P@yn; T=tn@P.T
    err.extend(abs(Q-np.array([r['Q_mu'],r['Q_nu'],r['Q_0']])))
    err.extend(abs(T[:,:2]-np.array([[r['T_mu_Z'],r['T_nu_Z']],[r['T_mu_X'],r['T_nu_X']]])).ravel())
    margins.append(yn[1]-r['Y1Z_L']); margins.append(r['e1X_U']-tn[1,1]/yn[1]); sigerr.extend([abs(r[k]-pns(0.)[k]) for k in ['Q_mu','T_mu_Z','T_mu_X']])
assert min(margins)>=-1e-12 and max(err)<1e-12 and max(sigerr)<1e-12
# Intercept-resend channel independently evaluated using density matrices for all BB84 states.
X=np.array([[0,1],[1,0]],float); Z=np.diag([1.,-1.]); Y=np.array([[0,-1j],[1j,0]])
PZ=[np.diag([1.,0]),np.diag([0.,1])]; PX=[(np.eye(2)+X)/2,(np.eye(2)-X)/2]
chanerr=[]; rateerr=[]; root_checks=[]
for m in [0,4]:
    p=phase(m); q=qfiber(49.); pdep=1.5*q
    for f in np.linspace(0,1,201):
        e=[]
        for basis in [PZ,PX]:
            for state,other in [(basis[0],basis[1]),(basis[1],basis[0])]:
                ir=sum(M@state@M for M in PZ+PX)/2
                rho=(1-f)*state+f*ir
                rho=(1-pdep)*rho+pdep*(X@rho@X+Y@rho@Y+Z@rho@Z)/3
                rho=(1-p)*rho+p*Z@rho@Z
                e.append(float(np.trace(other@rho).real))
        chanerr.extend([abs(e[0]-e[1]),abs(e[2]-e[3]),abs(e[0]-xor(q,f/4)),abs(e[2]-xor(xor(q,f/4),p))])
        gn=1-(1-eta(49))**n; yn=gn+DARK*(1-gn); Q=P@yn
        T=np.array([gn*b+DARK*(1-gn)/2 for b in [e[0],e[2]]])@P.T
        # Direct formula, independently assembled from sums.
        y=max(0.,MU/(MU*NU-NU**2)*(np.exp(NU)*Q[1]-(NU/MU)**2*np.exp(MU)*Q[0]-(1-(NU/MU)**2)*Q[2]))
        eclip=min(.5,(np.exp(NU)*T[1,1]-T[1,2])/(NU*y)) if y>0 else .5
        signed=W*(MU*np.exp(-MU)*y*(1-h2(eclip))-FEC*Q[0]*h2(T[0,0]/Q[0]))
        rateerr.append(abs(signed-intercept(float(f),m=m)['S']))
    rt=root(m); res=intercept(rt,m=m)['S']; assert abs(res)<1e-12 and intercept(rt-1e-6,m=m)['S']>0 and intercept(rt+1e-6,m=m)['S']<0
    assert np.all(np.diff([intercept(float(f),m=m)['S'] for f in np.linspace(0,1,401)])<=1e-13)
    root_checks.append(dict(m=m,root=rt,residual=res,minus=intercept(rt-1e-6,m=m)['S'],plus=intercept(rt+1e-6,m=m)['S']))
assert max(chanerr)<1e-12 and max(rateerr)<1e-12
# Random common photon-number yields/error yields with independent vacuum bit.
rng=np.random.default_rng(2026121419); N=10000; n=np.arange(16); weights=np.exp(-INTENSITIES[:,None])*INTENSITIES[:,None]**n/factorial(n)
y=rng.random((N,2,len(n))); e=rng.random((N,2,len(n)));e[:,:,0]=.5
Q=y@weights.T; T=(y*e)@weights.T;c=(NU/MU)**2
lo=np.maximum(0,(np.exp(NU)*Q[:,:,1]-c*np.exp(MU)*Q[:,:,0]-(1-c)*Q[:,:,2])/(NU*(1-NU/MU)))
num=np.exp(NU)*T[:,1,1]-T[:,1,2];u=np.minimum(1,np.divide(num,NU*lo[:,1],out=np.ones(N),where=lo[:,1]>0))
assert np.all(lo<=y[:,:,1]+1e-12) and np.all(u>=e[:,1,1]-1e-12)
# Reference values from V8 and V10 (rounded published numbers).
a,b=pns(0),pns(1);i0,i4=intercept(.25,m=0),intercept(.25,m=4)
assert abs(a['R']*1e6-158.633)<.001 and b['R']==0
assert abs(i4['R']*1e6-122.017)<.001 and i0['R']==0
assert abs(intercept(0,m=0)['R']*1e6-747)<1 and abs(intercept(0,m=4)['R']*1e6-1081)<1
# Optional illustrative detection-only diagnostic: known exact reference, fixed sample size.
# Not used in manuscript's rates and not evidence of Eve in a real system.
rng=np.random.default_rng(2026121420); diagnostics=[]
for lam in [0.,1.]:
    p=pns(lam);Nclass=1000000; d=rng.binomial(Nclass,p['Q_nu']);tail=.005
    low=beta.ppf(tail,d,Nclass-d+1) if d else 0.;high=beta.ppf(1-tail,d+1,Nclass-d) if d<Nclass else 1.
    diagnostics.append(dict(lam=lam,Nclass=Nclass,Dnu=int(d),Qnu_low=float(low),Qnu_high=float(high),nominal_reference_in_interval=bool(low<=a['Q_nu']<=high)))
res=dict(pns_photon_sum_profiles=201,pns_probability_max_abs=float(max(err)),pns_signal_invariance_max_abs=float(max(sigerr)),pns_min_bound_margin=float(min(margins)),intercept_channel_configurations=402,channel_probability_max_abs=float(max(chanerr)),intercept_rate_max_abs=float(max(rateerr)),random_common_profiles=10000,random_profile_seed=2026121419,max_yield_violation=float(max(0,np.max(lo-y[:,:,1]))),max_error_violation=float(max(0,np.max(e[:,1,1]-u))),roots=root_checks,pns_nominal=a,pns_extreme=b,weak_gain_reduction_pct=100*(1-b['Q_nu']/a['Q_nu']),intercept_25_no_dd=i0,intercept_25_cpmg4=i4,intercept_nominal_0=intercept(0,m=0),intercept_nominal_4=intercept(0,m=4),diagnostic=diagnostics)
(D/'eve_checks.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
