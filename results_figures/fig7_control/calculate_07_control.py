# Figure 7: exact budget and verified distance frontiers on the nominal finite optical grid.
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

R=1e-5
LM=np.linspace(90,165,301); XM=np.logspace(-2,2,161)
MU1=MU[:,0]; NU1=.002*MU1

def main():
    STATS.update({k:0 for k in STATS}); COUNTS.update({k:0 for k in COUNTS})
    budgets=[]; margins=[]
    for L in LM:
        t=prepare(float(L)); b,_,_=exact_threshold(t,R); budgets.append(b); margins.append(float(np.max(signed(t,0.))-R))
    B=np.array(budgets); perfect=np.array(margins)
    pd.DataFrame({'L_km':LM,'Pcrit_probability':B,'perfect_signed_margin':perfect}).to_csv(DATA/'control_budgets.csv',index=False)
    ideal=reach(0.,r=R); tol=1e-6
    roots=0; fallback=0; maxres=0.; root_maxdiff=0.; direct_near=0; node_count=0; changes=0; sample_checks=0
    margin_min=float('inf'); sections=[]
    for j,cal in enumerate((True,False)):
        P=np.array([pz(XM,m,cal) for m in SEQ]); tag=f'1{j}'
        assert np.all(np.diff(P,axis=0)<=1e-14)
        cat=np.full((len(LM),len(XM)),5,dtype=int)
        for k in range(4,-1,-1):cat[P[k,None,:]<B[:,None]]=k
        cat[perfect<=0,:]=6
        for a,b in np.argwhere(np.any(np.abs(B[:,None,None]-P[None,:,:])<=GUARD,axis=1)):
            vals=[opt(float(LM[a]),float(p))-R for p in P[:,b]]; direct_near+=1
            if any(abs(v)<=1e-15 for v in vals):raise ArithmeticError('indeterminate classification: increase precision')
            cat[a,b]=6 if perfect[a]<=0 else next((i for i,v in enumerate(vals) if v>0),5)
        bnd=pd.DataFrame({'x':XM,'ideal':ideal})
        for k,m in enumerate(SEQ):
            arr=[]
            for p in P[k]:
                p=float(p); l=reach(p,MU1,NU1,R)
                left=opt(l-tol,p)-R; right=opt(l+tol,p)-R
                if not (left>0 and right<0):
                    l=reach(p,r=R);fallback+=1;left=opt(l-tol,p)-R;right=opt(l+tol,p)-R
                assert left>0 and right<0
                margin_min=min(margin_min,left,-right)
                maxres=max(maxres,abs(opt(l,p)-R));arr.append(l);roots+=1
            bnd[f'N{m}']=arr
        assert np.all(np.diff(bnd[[f'N{m}' for m in SEQ]].to_numpy(),axis=1)>=-tol)
        assert np.all(bnd.N8<=ideal+tol)
        rtcat=np.full(cat.shape,5,dtype=int)
        for k in range(4,-1,-1):rtcat[LM[:,None]<bnd[f'N{SEQ[k]}'].to_numpy()[None,:]]=k
        rtcat[LM>=ideal,:]=6
        assert np.array_equal(rtcat,cat)
        node_count+=cat.size
        ref=pd.read_csv(ROOT/'reference'/f'F5_grid_{tag}.csv',index_col=0).to_numpy(dtype=int)
        changes+=int(np.sum(ref!=cat))
        refb=pd.read_csv(ROOT/'reference'/f'F5_reach_{tag}.csv')
        root_maxdiff=max(root_maxdiff,float(np.max(np.abs(bnd.to_numpy()-refb.to_numpy()))))
        bnd.to_csv(DATA/f'F5_reach_{tag}.csv',index=False)
        pd.DataFrame(cat,index=LM,columns=XM).to_csv(DATA/f'F5_grid_{tag}.csv',index_label='L_km')
        edges=[np.full(len(XM),90.),*[bnd[f'N{m}'].to_numpy() for m in SEQ],np.full(len(XM),ideal),np.full(len(XM),165.)]
        for k in range(7):
            xx=np.r_[XM,XM[::-1],XM[0]]; ll=np.r_[edges[k],edges[k+1][::-1],edges[k][0]]
            pd.DataFrame({'L':ll,'x':xx}).to_csv(DATA/f'region_{tag}_{k}.csv',index=False)
        for a in [120,151,180,200,205,220]:
            for b in [0,40,80,120,160]:
                vals=[opt(float(LM[a]),float(p))-R for p in P[:,b]]
                dc=6 if opt(float(LM[a]),0.)<=R else next((k for k,v in enumerate(vals) if v>0),5)
                assert dc==cat[a,b];sample_checks+=1
        for x0 in (.01,.1,1.,10.,100.):
            ix=int(np.argmin(abs(np.log(XM/x0))))
            vals=[opt(140,float(p)) for p in P[:,ix]]
            winner=next((m for m,v in zip(SEQ,vals) if v>R),None)
            sections.append([j,x0,winner,*[1e6*max(0,v) for v in vals]])
        print('Panel',j,'verified',flush=True)
    assert changes==0 and root_maxdiff<1e-6
    pd.DataFrame(sections,columns=['calibration','x','minimum_tested_pulses',*[f'R_m{m}_per_million' for m in SEQ]]).to_csv(DATA/'control_140km.csv',index=False)
    reference=[]
    for m in [0,1,2,3,4,8]:
        p=float(pz(1.,m)); v=opt(140,p)
        reference.append(dict(m=m,p_percent=100*p,R_per_million=1e6*max(0,v),strictly_feasible=bool(v>R),in_main_family=m in SEQ))
    b140,_,_=exact_threshold(prepare(140.),R)
    assert abs(b140-.00236235932273)<1e-12
    assert opt(140,.002362359325)-R<0
    report={'target_bits_per_gate':R,'distance_nodes':len(LM),'correlation_nodes':len(XM),'calibrations':2,'map_nodes':node_count,'control_comparisons':node_count*len(SEQ),'physical_probability_values':2*len(XM)*len(SEQ),'Monte_Carlo_blocks':0,'optical_pairs_per_full_grid':NU.size,'boundary_roots_verified':roots,'boundary_full_grid_fallbacks':fallback,'boundary_bracket_halfwidth_km':tol,'minimum_signed_bracket_margin_bits_per_gate':margin_min,'max_boundary_root_signed_residual':maxres,'reference_max_boundary_difference_km':root_maxdiff,'reference_category_changes':changes,'near_budget_direct_checks':direct_near,'direct_map_node_checks':sample_checks,'perfect_reach_km':ideal,'Pcrit140_percent':100*b140,'at_reference':reference,'full_grid_and_reduced_direct_counts':COUNTS,'inverse_stats':STATS,'environment':{'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__},'all_checks_passed':True}
    (DATA/'control_checks.json').write_text(json.dumps(report,indent=2)+'\n'); print(json.dumps(report,indent=2));print('PASS: Figure 7 numerical checks.')
if __name__=='__main__':main()
