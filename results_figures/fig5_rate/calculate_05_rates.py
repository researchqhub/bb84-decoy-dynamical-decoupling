# Deterministic rate and reach calculation derived from the integrated-model notebook.
from pathlib import Path
import numpy as np, pandas as pd, json, hashlib, platform
import scipy
from scipy.special import xlogy
from scipy.optimize import brentq
def display(x): print(x)
from scipy.optimize import minimize_scalar

ROOT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
if ROOT.name=='figures': ROOT=ROOT.parent
DATA=ROOT/'data'; DATA.mkdir(exist_ok=True)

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

HINV_X = np.linspace(0,0.5,200001)
HINV_Y = h2(HINV_X)

def budget(L,mu,nu,r):
    A,B,e,k = terms(L,mu,nu)
    z = 1 - np.divide(B+r/W, A, out=np.full_like(A,np.inf), where=A>0)
    ok=(A>0)&(k>0)&(e>=0)&(z>0)&(z<=1)
    root = np.interp(np.clip(z,0,1), HINV_Y, HINV_X)
    return np.divide(root-e, k, out=np.full_like(A,-np.inf), where=ok)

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

def Pcrit(L,r,mu=MU,nu=NU):
    value = float(np.max(budget(L,mu,nu,r)))
    return value if value > 0 else -np.inf  # no strictly feasible budget

COUNTS={"direct_calls":0,"rate_evaluations":0}
_original_direct=direct
def direct(L,p,mu,nu):
    a=_original_direct(L,p,mu,nu)
    COUNTS["direct_calls"]+=1
    COUNTS["rate_evaluations"]+=np.size(a)
    return a
def opt(L,p,mu=MU,nu=NU):
    return float(np.max(direct(L,p,mu,nu)))

def reach(p,mu=MU,nu=NU,r=0.0):
    return brentq(lambda L: opt(L,p,mu,nu)-r, 0, 200, xtol=1e-12)

# Numerical checks
xs=np.logspace(-2,2,101)
assert np.allclose(K(xs,0), xs-xs**2*(-np.expm1(-1/xs)), rtol=1e-9, atol=1e-12)
assert np.allclose(pz(xs,0,True), -0.5*np.expm1(-CHI_FREE))


P0=float(pz(1,0)); P4=float(pz(1,4))

def main():
    COUNTS.update(direct_calls=0,rate_evaluations=0)
    rows=[]
    for label,mu,nu in [('Initial',MU0,NU0),('300 x 55',*grid(300,55)),('600 x 109',MU,NU),('Ratio >= 0.02',*grid(lo=.02)),('Ratio >= 0.10',*grid(lo=.10))]:
        for r in TARGETS:
            a,b=[reach(p,mu,nu,r) for p in (P0,P4)]
            for p,l in [(P0,a),(P4,b)]: assert opt(l-1e-4,p,mu,nu)>r and opt(l+1e-4,p,mu,nu)<r
            rows.append([label,r*1e6,a,b,b-a])
    reach_df=pd.DataFrame(rows,columns=['Source','Target','No DD (km)','CPMG-4 (km)','Gain (km)']);reach_df.to_csv(DATA/'F4_reach.csv',index=False);display(reach_df.round(6))
    ends=[reach(p,mu,nu) for p in (P0,P4) for mu,nu in [(MU0,NU0),(MU,NU)]]
    LR=np.unique(np.r_[np.linspace(0,170,341),[l-dl for l in ends for dl in np.geomspace(1e-5,.5,25)],reach_df.iloc[:,2:4].to_numpy().ravel(),49,140]);rate_df=pd.DataFrame({'L':LR});points=[]
    for N,p in [(0,P0),(4,P4)]:
        for label,mu,nu in [('opt',MU,NU),('fixed',MU0,NU0)]:
            y=np.array([opt(l,p,mu,nu) for l in LR]);rate_df[f'{label}{N}']=np.where(y>0,1e6*y,np.nan);rate_df[f'raw_{label}{N}']=y
        for l in (49,100,140):
            i,j=np.unravel_index(np.argmax(direct(l,p,MU,NU)),NU.shape);points.append([l,N,1e6*max(0,opt(l,p,MU0,NU0)),1e6*max(0,opt(l,p)),float(MU[i,0]),float(NU[i,j])])
        assert np.all(rate_df[f'raw_opt{N}']>=rate_df[f'raw_fixed{N}']-1e-12)
        assert np.all(np.diff(np.maximum(0,rate_df[f'raw_opt{N}']))<=1e-11)
    for label in ('fixed','opt'):assert np.all(rate_df[f'raw_{label}4']>=rate_df[f'raw_{label}0']-1e-12)
    rate_df.to_csv(DATA/'F4_rates.csv',index=False,na_rep='nan');rate_points=pd.DataFrame(points,columns=['L','N','Initial','Optimized','mu','nu']);rate_points.to_csv(DATA/'F4_points.csv',index=False);display(rate_points.round(7))
    # Perfect-phase sensitivity at 140 km for all three source constraints.
    ideal140=[]
    for lo in (.002,.02,.10):
        m,v=grid(lo=lo);ideal140.append([lo,1e6*max(0,opt(140,0.,m,v))])
    ideal140=pd.DataFrame(ideal140,columns=['nu/mu lower bound','Perfect phase rate (bits/million)']);ideal140.to_csv(DATA/'F4_perfect_phase_sensitivity.csv',index=False);display(ideal140.round(6))
    assert ideal140.iloc[-1,1]<10
    comparisons={}
    for f in sorted(DATA.glob('F4_*.csv')):
        ref=ROOT/'reference'/f.name
        if not ref.exists(): continue
        a,b=pd.read_csv(f),pd.read_csv(ref)
        assert list(a.columns)==list(b.columns) and a.shape==b.shape
        for c in a:
            if pd.api.types.is_numeric_dtype(a[c]):
                np.testing.assert_allclose(a[c],b[c],rtol=2e-9,atol=2e-9,equal_nan=True)
            else: assert a[c].equals(b[c])
        comparisons[f.name]={'byte_identical':f.read_bytes()==ref.read_bytes(),'sha256':hashlib.sha256(f.read_bytes()).hexdigest()}
    cross=reach_df[(reach_df.Source=='600 x 109') & reach_df.Target.isin([10,100])]
    cross[['Target','No DD (km)','CPMG-4 (km)']].to_csv(DATA/'rate_crossings.csv',index=False)
    diffs=[]
    for L in (0,49,100,127.72,140,158.42):
        for p in (P0,P4):
            A,B,e,k=terms(L,MU,NU)
            e=np.where(np.isfinite(e)&(e>=0),np.minimum(.5,e+k*p),.5)
            signed=W*(A*(1-h2(e))-B)
            diffs.append(float(np.max(np.abs(signed-_original_direct(L,p,MU,NU)))))
    assert max(diffs)<1e-12
    check={'grid_distance_points':len(LR),'plotted_curve_slots':4*len(LR),'finite_positive_plot_values':int(rate_df[['opt0','fixed0','opt4','fixed4']].notna().sum().sum()),'main_curve_rate_evaluations':int(2*len(LR)*(600*109+1)),'total_rate_evaluations_original_calculation':int(COUNTS['rate_evaluations']),'direct_calls':COUNTS['direct_calls'],'independent_affine_configurations':12,'independent_affine_grid_comparisons':12*600*109,'max_affine_difference':max(diffs),'monte_carlo_blocks':0,'references':comparisons,'environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__}}
    (DATA/'rate_checks.json').write_text(json.dumps(check,indent=2)+'\n')
    print(json.dumps(check,indent=2)); print('PASS: Figure 5 numerical checks.')

if __name__=='__main__': main()
