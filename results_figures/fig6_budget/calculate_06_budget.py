# Figure 6: inverse phase-error budget on the nominal optical grid.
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

def legacy_interpolated_budget(L,mu,nu,r):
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

# Interpolation screens candidate optima only; exact roots and signed checks decide.
STATS={'pairs_screened':0,'candidate_roots':0,'affine_rate_evaluations':0,'full_grid_brackets':0}
GUARD=1e-10

def prepare(L):
    A,B,e,k=terms(L,MU,NU)
    good=(A>0)&np.isfinite(e)&np.isfinite(k)&(e>=0)&(k>0)
    return A,B,e,k,good

def signed(t,p):
    A,B,e,k,good=t
    STATS['affine_rate_evaluations']+=A.size
    return W*(A*(1-h2(np.where(good,np.minimum(.5,e+k*p),.5)))-B)

def exact_threshold(t,r):
    A,B,e,k,good=t
    STATS['pairs_screened']+=A.size
    z=1-np.divide(B+r/W,A,out=np.full_like(A,np.inf),where=A>0)
    ok=good&(z>0)&(z<=1)&(e<.5)
    # Convex inverse of concave increasing h2: chord interpolant upper bounds root.
    upper=np.divide(np.interp(np.clip(z,0,1),HINV_Y,HINV_X)-e,k,out=np.full_like(A,-np.inf),where=ok)
    first=np.unravel_index(np.argmax(upper),upper.shape)
    if not np.isfinite(upper[first]) or np.max(signed(t,0.))<=r:
        return np.nan,None,float(upper[first])
    def solve(i):
        STATS['candidate_roots']+=1
        root=brentq(lambda u:float(h2(u))-float(z[i]),0,.5,xtol=5e-16,rtol=9e-16)
        return float((root-e[i])/k[i])
    best=solve(first); winner=first
    for i in zip(*np.where(upper>=best-GUARD)):
        if i==first: continue
        q=solve(i)
        if q>best: best,winner=q,i
    if best<=0: return np.nan,None,float(np.max(upper))
    assert np.max(signed(t,max(0.,best-GUARD)))>r and np.max(signed(t,best+GUARD))<r
    STATS['full_grid_brackets']+=1
    return best,winner,float(np.max(upper))

def strict_decision(L,p,r,atol=1e-15):
    if not np.isfinite([L,p,r]).all() or L<0 or not 0<=p<=.5 or r<0: raise ValueError('outside nominal domain')
    v=opt(L,p)-r
    return ('feasible' if v>atol else 'infeasible' if v< -atol else 'indeterminate: increase precision'),v

def high_precision(L,p,r,i):
    import mpmath as mp
    with mp.workdps(65):
        m=lambda x:mp.mpf(str(x))
        mu=m('.02')+(m('1.2')-m('.02'))*i[0]/599
        nu=mu*(m('.002')+(m('.95')-m('.002'))*i[1]/108)
        eta=m('.85')*mp.power(10,-m('.02')*m(L));q=2*min(m('.005')*(1+m(L)/10),m('.5'))/3; d=m('1e-5')
        def opta(a):
            g=-mp.expm1(-a*eta);Q=g+(1-g)*d
            return g,Q,g*q+(1-g)*d/2
        gm,Qm,Tm=opta(mu);gn,Qn,Tn=opta(nu);c=(nu/mu)**2
        Y=(mp.exp(nu)*Qn-c*mp.exp(mu)*Qm-(1-c)*d)/(nu*(1-nu/mu)); A=mu*mp.exp(-mu)*Y
        def h(u):return -u*mp.log(u,2)-(1-u)*mp.log(1-u,2)
        B=m('1.16')*Qm*h(Tm/Qm);e0=(mp.exp(nu)*Tn-d/2)/(nu*Y);k=mp.exp(nu)*gn*(1-2*q)/(nu*Y)
        def f(pp):return m('.2')*(A*(1-h(e0+k*pp))-B)-m(r)
        root=mp.findroot(f,(m('.002'),m('.003')))
        return {'grid_index':[int(a) for a in i],'mu':str(mu),'nu':str(nu),'root':mp.nstr(root,45),'signed_residual':mp.nstr(f(m(p)),40)}

def main():
    STATS.update({k:0 for k in STATS}); COUNTS.update({k:0 for k in COUNTS})
    ideal=[reach(0.,r=r) for r in TARGETS]
    pts=pd.DataFrame([[r,n,reach(p,r=r)] for r in TARGETS for n,p in [(0,P0),(4,P4)]],columns=['r','n','L'])
    L=np.unique(np.r_[np.linspace(0,170,341),np.linspace(120,165,451),pts.L,ideal,[l-dl for l in ideal for dl in np.geomspace(1e-5,.2,20)]])
    C=np.full((len(L),3),np.nan)
    for j,l in enumerate(L):
        t=prepare(float(l))
        for k,r in enumerate(TARGETS):
            if l>ideal[k]: continue
            if l==ideal[k]: C[j,k]=0; continue
            value,i,approx=exact_threshold(t,r); C[j,k]=100*value
            assert np.isfinite(value),(l,r)
    df=pd.DataFrame({'fiber_distance_km':L,'positive_key':np.minimum(C[:,0],50),'r10':np.minimum(C[:,1],50),'r100':np.minimum(C[:,2],50),'no_dd_at_x1':100*P0,'cpmg4_at_x1':100*P4})
    df.to_csv(DATA/'figure2_budget_data.csv',index=False,na_rep='nan');pts.to_csv(DATA/'budget_crossings.csv',index=False)
    p140,i,approx=exact_threshold(prepare(140),1e-5)
    pd.DataFrame({'L':[140],'Pcrit_percent':[100*p140]}).to_csv(DATA/'budget_140.csv',index=False)
    for k,r in enumerate(TARGETS):
        sub=pts[pts.r==r].copy();sub['p_percent']=100*np.where(sub.n==0,P0,P4);sub.to_csv(DATA/f'budget_markers_{k}.csv',index=False)
        for row in sub.itertuples():
            p=P0 if row.n==0 else P4
            assert abs(opt(row.L,p)-r)<1e-14 and opt(row.L-1e-4,p)>r and opt(row.L+1e-4,p)<r
    direct_checks=[]; table=[]
    for l in [49,80,100,120,130,140,150]:
        row={'L':l};t=prepare(l)
        for r in TARGETS:
            value,winner,_=exact_threshold(t,r);row[str(int(1e6*r))]=100*value if np.isfinite(value) else None
            if np.isfinite(value):
                resid=opt(l,value)-r;assert abs(resid)<1e-14
                assert opt(l,max(0,value-GUARD))>r and opt(l,value+GUARD)<r
                direct_checks.append(abs(resid))
        table.append(row)
    probe=.002362359325;status,residual=strict_decision(140,probe,1e-5)
    v=direct(140,probe,MU,NU);top=np.unravel_index(np.argmax(v),v.shape);hp=high_precision(140,probe,1e-5,top)
    sorted_top=np.partition(v.ravel(),-2)[-2:];margin=float(np.max(sorted_top)-np.min(sorted_top))
    assert float(hp['signed_residual'])<0 and margin>1e-12 and p140<probe<approx
    reference={};ref=ROOT/'reference'/'figure2_budget_data.csv'
    if ref.exists():
        b=pd.read_csv(ref);assert b.shape==df.shape
        np.testing.assert_allclose(df.fiber_distance_km,b.fiber_distance_km,atol=2e-10,rtol=0)
        assert np.array_equal(np.isnan(df.to_numpy()),np.isnan(b.to_numpy()))
        err=float(np.nanmax(np.abs(df.to_numpy()-b.to_numpy())));assert err<1e-5
        reference['curve_max_abs_percentage_points']=err
        for name,a in [('budget_crossings.csv',pts),('budget_140.csv',pd.read_csv(DATA/'budget_140.csv'))]:
            b=pd.read_csv(ROOT/'reference'/name);reference[name+'_max_abs']=float(np.max(np.abs(a.to_numpy()-b.to_numpy())))
    checks={'plot_distances':len(L),'target_curves':3,'plot_grid_configurations':len(L)*3,'pairs_per_grid':NU.size,'plot_positive_points':int(np.sum(C>0)),'stats_including_table_and_140':STATS,'direct_counts':COUNTS,'Monte_Carlo_blocks':0,'reference_comparisons':reference,'max_direct_root_residual_bits_per_gate':max(direct_checks),'direct_root_checks':len(direct_checks),'Pcrit140_percent':100*p140,'interpolated140_percent':100*approx,'probe':probe,'probe_double_signed_residual':residual,'probe_double_decision':status,'probe_winner_gap_bits_per_gate':margin,'probe_high_precision':hp,'table_budgets_percent':table,'crossings':pts.to_dict(orient='records'),'ideal_reaches_km':ideal,'no_dd_percent':100*P0,'CPMG4_percent':100*P4,'environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__},'all_checks_passed':True}
    (DATA/'budget_checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8');print(json.dumps(checks,indent=2));print('PASS: Figure 6 numerical checks.')
if __name__=='__main__': main()
