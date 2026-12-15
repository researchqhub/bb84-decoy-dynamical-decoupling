"""Figure 3: original V10/V11 deterministic model and count-level Monte Carlo.
Run from any directory. All outputs are relative to this file (or notebook cwd).
The random draw order, seed, parameter grid and estimator are preserved.
"""
from pathlib import Path
import json, hashlib, platform, math
import numpy as np
import pandas as pd
import scipy
from scipy.special import xlogy
from scipy.integrate import solve_ivp
ROOT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
NPI=(0,1,2,4)
# Constants
DARK, FEC, W = 1e-5, 1.16, 0.20
TAU_US, CHI_FREE = 10.0, 0.1
MU0, NU0 = 0.1, 0.02
TARGETS = [0.0, 1e-5, 1e-4]
TARGET_LABELS = ['Positive key', '10 bits / million emitted gates', '100 bits / million emitted gates']
TARGET_SHORT = ['0', '10', '100']
SEQ = [0, 1, 2, 4, 8]
SEQ_NAMES = ['No DD', 'Hahn echo', 'CPMG-2', 'CPMG-4', 'CPMG-8']
COLORS = {
    'No DD':'#303030',
    'Hahn echo':'#0072B2',
    'CPMG-2':'#D55E00',
    'CPMG-4':'#009E73',
    'CPMG-8':'#6A3D9A',
    'Positive key':'#0072B2',
    '10 bits / million emitted gates':'#D55E00',
    '100 bits / million emitted gates':'#6A3D9A',
}

# --- Math ---
def h2(e):
    e=np.clip(e,0,1)
    return -(xlogy(e,e)+xlogy(1-e,1-e))/np.log(2)

def K(x,N):
    x=np.asarray(x,dtype=float)
    if np.any(x<=0):
        raise ValueError('x must be positive')
    edges=np.r_[0,(np.arange(N)+.5)/N if N else [],1]
    d=np.diff(edges)
    s=(-1.0)**np.arange(N+1)
    acc=np.zeros_like(x)
    for i,di in enumerate(d):
        t=di/x
        u=-np.expm1(-t)
        inner=np.where(t<1e-4, x*(t*t/2-t**3/6+t**4/24-t**5/120), di-x*u)
        acc += x*inner
        for j in range(i+1,len(d)):
            gap = edges[j]-edges[i+1]
            acc += s[i]*s[j]*x*x*u*(-np.expm1(-d[j]/x))*np.exp(-gap/x)
    if np.any(acc < -1e-10):
        raise ArithmeticError('negative OU variance')
    return np.maximum(acc,0)

def pz(x,N,cal=True):
    amp2 = CHI_FREE/K(x,0) if cal else CHI_FREE/K(1.0,0)
    return -0.5*np.expm1(-amp2*K(x,N))

def optical(a,L,p):
    eta = 0.85*10**(-0.02*np.asarray(L))
    q = 2*np.minimum(0.005*(1+np.asarray(L)/10),0.5)/3
    g = -np.expm1(-a*eta)
    Q = g + (1-g)*DARK
    return Q, g*q + (1-g)*DARK/2, g*(q+(1-2*q)*p) + (1-g)*DARK/2

def ylower(mu,nu,Qm,Qn):
    c=(nu/mu)**2
    return np.maximum(0,(np.exp(nu)*Qn-c*np.exp(mu)*Qm-(1-c)*DARK)/(nu*(1-nu/mu)))

def terms(L,mu,nu):
    Qm,Tmz,_ = optical(mu,L,0.0)
    Qn,_,Tn0 = optical(nu,L,0.0)
    Y=ylower(mu,nu,Qm,Qn)
    eta=0.85*10**(-0.02*np.asarray(L))
    q=2*np.minimum(0.005*(1+np.asarray(L)/10),0.5)/3
    den=nu*Y
    valid=den>0
    e0=np.divide(np.exp(nu)*Tn0-DARK/2, den, out=np.full_like(Y,np.nan), where=valid)
    k=np.divide(np.exp(nu)*(-np.expm1(-nu*eta))*(1-2*q), den, out=np.full_like(Y,np.nan), where=valid)
    return mu*np.exp(-mu)*Y, FEC*Qm*h2(Tmz/Qm), e0, k

def direct(L,p,mu,nu):
    Qm,Tmz,_=optical(mu,L,p)
    Qn,_,Tnx=optical(nu,L,p)
    Y=ylower(mu,nu,Qm,Qn)
    num=np.exp(nu)*Tnx-DARK/2
    e=np.divide(num,nu*Y,out=np.ones_like(Y,dtype=float),where=Y>0)
    e=np.where((Y<=0)|(num<0),0.5,np.minimum(e,0.5))
    return W*(mu*np.exp(-mu)*Y*(1-h2(e))-FEC*Qm*h2(Tmz/Qm))

def counts(L,p,mu,nu,N_block,K_blocks,rng):
    # Order: signal Z/X, weak Z/X, vacuum Z/X, mismatched.
    n=rng.multinomial(int(N_block),[.2,.2,.0375,.0375,.0125,.0125,.5],size=K_blocks)[:,:6]
    probs=[optical(a,L,p) for a in (mu,nu,0.)]
    Q=np.repeat([u[0] for u in probs],2); T=np.array([[u[1],u[2]] for u in probs]).ravel()
    D=rng.binomial(n,Q); M=rng.binomial(D,T/Q)
    assert np.all((M<=D)&(D<=n))
    return n,D,M

def propagate(mu,nu,QL,QU,TL,TU):
    # Yield bound independently in Z and X, use actual vacuum bounds.
    rho=nu/mu
    y=np.maximum(0,(np.exp(nu)*QL[:,2:4]-rho*rho*np.exp(mu)*QU[:,:2]-(1-rho*rho)*QU[:,4:6])/(nu*(1-rho)))
    num=np.exp(nu)*TU[:,3]-TL[:,5]
    e=np.divide(num,nu*y[:,1],out=np.full_like(num,.5),where=y[:,1]>0)
    e=np.where((num<0)|(y[:,1]<=0),.5,np.clip(e,0,.5))
    ez=np.divide(TU[:,0],QL[:,0],out=np.full_like(num,.5),where=QL[:,0]>0)
    ez=np.clip(ez,0,.5)
    rate=W*np.maximum(0,mu*np.exp(-mu)*y[:,0]*(1-h2(e))-FEC*QU[:,0]*h2(ez))
    return e,rate


def independent_k(x,m):
    # Dimensionless OU auxiliary ODE, independent of segment covariance sum.
    edges=np.r_[0., (np.arange(m)+.5)/m if m else [], 1.]
    state=np.zeros(2)
    for j,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
        y=(-1.)**j
        sol=solve_ivp(lambda t,v:(y-v[0]/x,y*v[0]),(a,b),state,
                      method='DOP853',rtol=2e-12,atol=2e-14)
        if not sol.success: raise RuntimeError(sol.message)
        state=sol.y[:,-1]
    return state[1]

def independent_prediction(x,m):
    # Separate implementation: ODE and explicit Poisson-weighted yields/error yields.
    p=-math.expm1(-CHI_FREE*independent_k(x,m)/independent_k(x,0))/2
    eta=.85*10**(-49/50); q=2*(.005+.0005*49)/3
    def gain(a):
        Q=TZ=TX=0.
        for n in range(31):
            w=math.exp(-a)*a**n/math.factorial(n)
            g=1-(1-eta)**n; bg=(1-g)*DARK
            Q+=w*(g+bg); TZ+=w*(g*q+bg/2); TX+=w*(g*(q+(1-2*q)*p)+bg/2)
        return Q,TZ,TX
    Qm,Tmz,_=gain(MU0); Qn,_,Tnx=gain(NU0); Q0,_,T0x=gain(0.)
    rho=NU0/MU0
    Y=max(0.,(math.exp(NU0)*Qn-rho**2*math.exp(MU0)*Qm-(1-rho**2)*Q0)/(NU0*(1-rho)))
    e=min(.5,(math.exp(NU0)*Tnx-T0x)/(NU0*Y))
    def ent(u): return -sum(v*math.log2(v) for v in (u,1-u) if v>0)
    R=max(0.,W*(MU0*math.exp(-MU0)*Y*(1-ent(e))-FEC*Qm*ent(Tmz/Qm)))
    return 100*e,1e6*R

def main():
    X3=np.logspace(-2,2,241); sample_x=np.logspace(-2,2,9)
    transfer=pd.DataFrame({'x':X3}); samples=[]; rng=np.random.default_rng(2026121203)
    _,_,e_base,kappa=terms(49,MU0,NU0)
    raw_n=[];raw_d=[];raw_m=[]; contrasts=[]; all_contained=True
    for npi in NPI:
        p=pz(X3,npi,True)
        transfer[f'e{npi}']=100*np.minimum(.5,e_base+kappa*p)
        transfer[f'R{npi}']=1e6*np.maximum(0,[direct(49,float(v),MU0,NU0) for v in p])
        # Direct error-gain formula versus affine transfer on every point.
        for v in p:
            Qm,_,_=optical(MU0,49,float(v)); Qn,_,Tx=optical(NU0,49,float(v))
            Y=ylower(MU0,NU0,Qm,Qn)
            e_raw=(np.exp(NU0)*Tx-DARK/2)/(NU0*Y)
            contrasts.append(abs(float(e_raw-e_base-kappa*v)))
        for x in sample_x:
            n,d,m=counts(49,float(pz(x,npi)),MU0,NU0,200_000_000,2000,rng)
            assert np.all(n>0)
            raw_n.append(n);raw_d.append(d);raw_m.append(m)
            Q=d/n;T=m/n;e,R=propagate(MU0,NU0,Q,Q,T,T)
            er=100*e;rr=1e6*R
            samples.append([npi,x,er.mean(),*np.quantile(er,[.025,.975]),rr.mean(),*np.quantile(rr,[.025,.975])])
    transfer.to_csv(DATA/'selected_transfer.csv',index=False)
    transfer_mc=pd.DataFrame(samples,columns=['Npi','x','e','elo','ehi','R','Rlo','Rhi'])
    independent_e=[]; independent_R=[]
    for npi in NPI:
        s=transfer_mc[transfer_mc.Npi==npi].copy()
        for key in ('e','R'):
            s[key+'minus']=s[key]-s[key+'lo'];s[key+'plus']=s[key+'hi']-s[key]
        s.to_csv(DATA/f'selected_transfer_mc_{npi}.csv',index=False)
        for row in s.itertuples():
            p=float(pz(row.x,npi)); ee=100*min(.5,e_base+kappa*p); rr=1e6*max(0,direct(49,p,MU0,NU0))
            assert row.elo<=ee<=row.ehi and row.Rlo<=rr<=row.Rhi
            ie,ir=independent_prediction(row.x,npi)
            independent_e.append(abs(ie-ee)); independent_R.append(abs(ir-rr))
    transfer_mc.to_csv(DATA/'selected_transfer_mc.csv',index=False)
    # Store the actual simulated count arrays for independent reconstruction of all percentiles.
    np.savez_compressed(DATA/'block_counts.npz',n=np.asarray(raw_n),D=np.asarray(raw_d),M=np.asarray(raw_m),
                        sequences=NPI,x=sample_x,classes=['muZ','muX','nuZ','nuX','vacZ','vacX'])
    comparisons={}
    for file in sorted(DATA.glob('selected_transfer*.csv')):
        ref=ROOT/'reference'/file.name
        if not ref.exists():
            comparisons[file.name]={'status':'reference not supplied'};continue
        a=pd.read_csv(file);b=pd.read_csv(ref)
        assert list(a.columns)==list(b.columns) and a.shape==b.shape
        np.testing.assert_allclose(a,b,rtol=2e-10,atol=2e-10)
        comparisons[file.name]={'byte_identical':file.read_bytes()==ref.read_bytes(),
            'max_abs_difference':float(np.max(np.abs(a.to_numpy()-b.to_numpy()))),
            'sha256':hashlib.sha256(file.read_bytes()).hexdigest()}
    assert max(contrasts)<1e-12 and max(independent_e)<1e-9 and max(independent_R)<1e-7
    Qm,Tmz,_=optical(MU0,49,0.);Qn,_,_=optical(NU0,49,0.)
    Y=float(ylower(MU0,NU0,Qm,Qn))
    rows=[]
    for m in NPI:
        p=float(pz(1.,m));e=float(e_base+kappa*p);r=1e6*float(direct(49,p,MU0,NU0))
        row=transfer_mc[(transfer_mc.Npi==m)&np.isclose(transfer_mc.x,1.)].iloc[0]
        rows.append({'m':m,'pz_percent':100*p,'e_percent':100*e,'R_per_million':r,
                     'MC_e_mean':row.e,'MC_e_q025':row.elo,'MC_e_q975':row.ehi,
                     'MC_R_mean':row.R,'MC_R_q025':row.Rlo,'MC_R_q975':row.Rhi})
    checks={'seed':2026121203,'rng':'numpy.default_rng (PCG64)','grid_x':241,'sequences':list(NPI),
        'analytical_configurations':964,'plotted_analytical_values':1928,
        'MC_configurations':36,'blocks_per_configuration':2000,'MC_blocks':72000,
        'emitted_gates_per_block':200000000,'total_represented_gates':14400000000000,
        'direct_affine_comparisons':len(contrasts),'max_abs_affine_probability_difference':max(contrasts),
        'independent_ODE_Poisson_configurations':len(independent_e),'max_abs_independent_e_percentage_points':max(independent_e),
        'max_abs_independent_R_bits_per_million':max(independent_R),'analytic_values_inside_empirical_intervals':72,
        'reference_comparisons':comparisons,'Y1_lower':Y,'e_base':float(e_base),'kappa':float(kappa),
        'Qmu':float(Qm),'Qnu':float(Qn),'E_mu_Z':float(Tmz/Qm),'at_x1':rows,
        'environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__},
        'all_checks_passed':True}
    (DATA/'transfer_checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(checks,indent=2));print('PASS: Figure 3 numerical checks.')
if __name__=='__main__': main()
