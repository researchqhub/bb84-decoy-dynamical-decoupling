"""Figure 4: deterministic rate-maximizing search on the nominal optical grid.
Deterministic optimization on the manuscript grid, with archived CSV comparison.
"""
from pathlib import Path
import json, hashlib, platform
import numpy as np
import pandas as pd
import scipy
from scipy.special import xlogy, lambertw
ROOT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
DATA=ROOT/'data'
DATA.mkdir(exist_ok=True)
DARK,FEC,W=1e-5,1.16,.20
CHI_FREE=.1
NPI=(0,1,2,4)
# Model functions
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

def grid(n=600,m=109,lo=0.002):
    mu=np.linspace(0.02,1.2,n)[:,None]
    return mu, mu*np.linspace(lo,0.95,m)[None,:]

MU,NU = grid()


def source_star(L,p):
    mu1=MU[:,0];nu1=NU[:,0]
    v=direct(L,p,mu1,nu1);i=int(np.argmax(v))
    return (float(mu1[i]),float(v[i])) if v[i]>0 else (np.nan,float(v[i]))

def main():
    X4=np.logspace(-2,2,241); L4=np.linspace(0,160,321)
    source_x=pd.DataFrame({'x':X4});source_L=pd.DataFrame({'L':L4}); source_rows=[]; diffs=[]; refinement=[]
    fine_mu=np.linspace(.02,1.2,1200); fine_nu=.002*fine_mu
    for npi in NPI:
        source_x[f'mu{npi}']=[source_star(49,float(pz(x,npi)))[0] for x in X4]
        source_L[f'mu{npi}']=[source_star(l,float(pz(1,npi)))[0] for l in L4]
        for l,x in [(49,.01),(49,.1),(49,1),(49,10),(49,100),(0,1),(100,1),(140,1),(150,1)]:
            p=float(pz(x,npi)); m,s=source_star(l,p); full=direct(l,p,MU,NU);i,j=np.unravel_index(np.argmax(full),full.shape)
            diffs.append(abs(float(s-full[i,j])))
            assert diffs[-1]<1e-12
            if s>0: assert np.isclose(m,MU[i,0]) and np.isclose(NU[i,j]/m,.002)
            q=2*min(.005*(1+l/10),.5)/3;H=1-h2(q+(1-2*q)*p);C=FEC*h2(q)
            approx=float(1-lambertw(np.e*C/H).real) if H>C>0 else np.nan
            source_rows.append([l,x,npi,m,.002*m,1e6*max(0,s),approx])
            v=direct(l,p,fine_mu,fine_nu); k=int(np.argmax(v)); sf=float(v[k])
            refinement.append({'L':l,'x':x,'m':npi,'mu600':None if s<=0 else m,'mu1200':None if sf<=0 else float(fine_mu[k]),'R600_per_million':1e6*max(0,s),'R1200_per_million':1e6*max(0,sf)})
    source_x.to_csv(DATA/'selected_source_x.csv',index=False,na_rep='nan');source_L.to_csv(DATA/'selected_source_L.csv',index=False,na_rep='nan')
    pts=pd.DataFrame(source_rows,columns=['L','x','Npi','mu','nu','bits_per_million','mu_Lambert']);pts.to_csv(DATA/'selected_source_points.csv',index=False)
    comp={}
    for path in sorted(DATA.glob('selected_source*.csv')):
        ref=ROOT/'reference'/path.name
        if ref.exists():
            a=pd.read_csv(path);b=pd.read_csv(ref);assert a.shape==b.shape and list(a.columns)==list(b.columns)
            np.testing.assert_allclose(a,b,rtol=2e-10,atol=2e-10,equal_nan=True)
            comp[path.name]={'byte_identical':path.read_bytes()==ref.read_bytes(),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()}
    # The two slices share exactly the same reference point.
    for m in NPI:
        a=source_x.loc[np.isclose(source_x.x,1),f'mu{m}'].iloc[0]
        b=source_L.loc[np.isclose(source_L.L,49),f'mu{m}'].iloc[0]
        assert a==b
    refinement=pd.DataFrame(refinement);refinement.to_csv(DATA/'grid_refinement.csv',index=False)
    md=float(np.nanmax(abs(refinement.mu600-refinement.mu1200)))
    rd=float(np.max(abs(refinement.R600_per_million-refinement.R1200_per_million)))
    checks={'correlation_nodes':241,'distance_nodes':321,'sequences':list(NPI),'sweep_searches':2248,'candidates_per_search':600,'sweep_candidate_evaluations':1348800,'full_grid_checks':36,'full_grid_candidates_per_check':65400,'full_grid_candidate_evaluations':2354400,'additional_reduced_grid_searches':36,'additional_reduced_grid_evaluations':21600,'refinement_searches':36,'refinement_candidate_evaluations':43200,'max_full_grid_rate_residual':max(diffs),'max_mu_difference_refinement':md,'max_rate_difference_refinement_bits_per_million':rd,'MC_blocks':0,'finite_plotted_values':int(source_x.iloc[:,1:].notna().sum().sum()+source_L.iloc[:,1:].notna().sum().sum()),'last_positive_sample_km':{str(m):float(source_L.loc[source_L[f'mu{m}'].notna(),'L'].max()) for m in NPI},'reference_comparisons':comp,'environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__}}
    (DATA/'source_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(json.dumps(checks,indent=2));print('PASS: Figure 4 numerical checks.')
if __name__=='__main__':main()
