from pathlib import Path
import numpy as np
from scipy.special import xlogy
from scipy.stats import beta
import matplotlib.pyplot as plt
import csv, json

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results'/'logical_characterization'
OUT.mkdir(parents=True,exist_ok=True)
DARK=1e-5
PZ=-np.expm1(-.1)/2
PI=np.array([.8,.15,.05])
S=.25
F=1.16
BASE=(.1,.02)
TAIL=.01/24
REPS=300
SEED=20261210


def h(x):
    x=np.clip(x,0,1)
    return -(xlogy(x,x)+xlogy(1-x,1-x))/np.log(2)


def channel(L, fixed_depol=False):
    eta=.85*10**(-.2*np.asarray(L)/10)
    ez=2*np.minimum(.005*(1+(49 if fixed_depol else np.asarray(L))/10),.5)/3
    return eta,ez,ez+PZ*(1-2*ez)

def obs(a,L,fixed_depol=False):
    eta,ez,ex=channel(L,fixed_depol)
    g=-np.expm1(-a*eta)
    no=1-g
    return g+DARK*no,ez*g+DARK*no/2,ex*g+DARK*no/2


def yield_lo(mu,nu,qm,qn,q0):
    c=(nu/mu)**2
    return np.maximum(0,(np.exp(nu)*qn-c*np.exp(mu)*qm-(1-c)*q0)/(nu*(1-nu/mu)))

def error_up(a,t,t0,y):
    num=np.exp(a)*t-t0
    val=np.divide(num,a*y,out=np.ones_like(np.asarray(y,dtype=float)),where=y>0)
    return np.where(num<0,1,np.minimum(1,val))

def rate(mu,y,eu,q,e):
    return PI[0]*S*np.maximum(0,mu*np.exp(-mu)*y*(1-h(np.minimum(eu,.5)))-F*q*h(e))

def asym(mu,nu,L,fixed_depol=False):
    qm,tmz,_=obs(mu,L,fixed_depol)
    qn,_,tnx=obs(nu,L,fixed_depol)
    y=yield_lo(mu,nu,qm,qn,DARK)
    return rate(mu,y,error_up(nu,tnx,DARK/2,y),qm,tmz/qm)


def comparison(L,mu=.1,nu=.02):
    eta,ez,ex=channel(L)
    qm,tmz,tmx=obs(mu,L)
    qn,_,tnx=obs(nu,L)
    yt=eta+DARK*(1-eta)
    et=(eta*ex+DARK*(1-eta)/2)/yt
    yn=np.maximum(0,(np.exp(mu)*qm-DARK-(np.expm1(mu)-mu))/mu)
    yd=yield_lo(mu,nu,qm,qn,DARK)
    un=np.minimum(1,(np.exp(mu)*qm-DARK)/mu)
    ud=np.minimum(un,(np.exp(nu)*qn-DARK)/nu)
    en=error_up(mu,tmx,DARK/2,yn)
    ed=error_up(nu,tnx,DARK/2,yd)
    return yt,yn,yd,un,ud,et,en,ed,rate(mu,yn,en,qm,tmz/qm),rate(mu,yd,ed,qm,tmz/qm),rate(mu,yt,et,qm,tmz/qm)


def cp(k,n,tail=TAIL):
    k=np.asarray(k); n=np.asarray(n)
    lo=np.where(k>0,beta.ppf(tail,np.maximum(k,1),np.maximum(n-k+1,1)),0.)
    hi=np.where(k<n,beta.ppf(1-tail,np.maximum(k+1,1),np.maximum(n-k,1)),1.)
    return np.where(n>0,lo,0),np.where(n>0,hi,1)

def iid_proxy(mu,nu,L,N,rng,reps=REPS):
    sizes=rng.multinomial(int(N),np.r_[np.repeat(PI*S,2),.5],size=reps)[:,:6].reshape(reps,3,2)
    q,tz,tx=obs(np.array([mu,nu,0.]),L)
    q=np.repeat(q[:,None],2,axis=1)
    t=np.stack([tz,tx],axis=1)
    det=rng.binomial(sizes,q)
    err=rng.binomial(det,t/q)
    ql,qu=cp(det,sizes)
    tl,tu=cp(err,sizes)
    y=yield_lo(mu,nu,qu[:,0,:],ql[:,1,:],qu[:,2,:])
    eu=error_up(nu,tu[:,1,1],tl[:,2,1],y[:,1])
    ehi=np.minimum(.5,np.divide(tu[:,0,0],ql[:,0,0],out=np.ones(reps),where=ql[:,0,0]>0))
    r=rate(mu,y[:,0],eu,qu[:,0,0],ehi)
    cover=((ql<=q)&(q<=qu)&(tl<=t)&(t<=tu)).all(axis=(1,2))
    return r,cover


def photon_mc(L,N,seed):
    rng=np.random.default_rng(seed)
    a=rng.choice(3,N,p=PI)
    ba=rng.integers(0,2,N); bb=rng.integers(0,2,N)
    n=rng.poisson(np.array([*BASE,0])[a])
    eta,ez,ex=channel(L)
    genuine=rng.random(N)<-np.expm1(n*np.log1p(-eta))
    dark=rng.random(N)<DARK
    det=genuine|dark
    err=(genuine&(rng.random(N)<np.where(ba==0,ez,ex)))|(~genuine&dark&(rng.random(N)<.5))
    rows=[]
    for j,aa in enumerate([*BASE,0]):
        q,tz,tx=obs(aa,L)
        for b,t in enumerate([tz,tx]):
            mask=(a==j)&(ba==b)&(bb==b)
            size=int(mask.sum()); d=int((mask&det).sum()); m=int((mask&err).sum())
            rows.append([L,j,b,size,d,m,q,t,(d-size*q)/np.sqrt(size*q*(1-q)),(m-size*t)/np.sqrt(size*t*(1-t))])
    return rows

def save(fig,name):
    fig.tight_layout(); fig.savefig(OUT/(name+'.png'),dpi=200); plt.close(fig)

def csvout(name,head,rows):
    with (OUT/(name+'.csv')).open('w',newline='') as f:
        w=csv.writer(f); w.writerow(head); w.writerows(rows)

def grid():
    m,v=np.meshgrid(np.linspace(.025,1.2,120),np.geomspace(.002,.95,100))
    return m,v


def figure_b1():
    L=np.linspace(1,77,153); yt,yn,yd,un,ud,*_=comparison(L)
    fig,ax=plt.subplots(1,2,figsize=(9,3.7))
    ax[0].fill_between(L,yn,un,alpha=.25,label='Signal + vacuum')
    ax[0].fill_between(L,yd,ud,alpha=.55,label='Vacuum + weak')
    ax[0].plot(L,yt,'k--',label='Honest reference')
    ax[0].set(xlabel='Fiber length (km)',ylabel='Single-photon yield',title='(a) Outer intervals'); ax[0].legend(fontsize=8)
    ax[1].plot(L,(un-yn)/yt,label='Signal + vacuum'); ax[1].plot(L,(ud-yd)/yt,label='Vacuum + weak')
    ax[1].set(xlabel='Fiber length (km)',ylabel='Interval width / honest yield',yscale='log',title='(b) Relative uncertainty'); ax[1].legend(fontsize=8)
    save(fig,'B1_yield'); csvout('B1_yield',['L','true','lo_no_weak','lo_weak','hi_no_weak','hi_weak'],zip(L,yt,yn,yd,un,ud))


def figure_b2():
    L=np.linspace(1,77,153); *_,et,en,ed,rn,rd,ro=comparison(L)
    fig,ax=plt.subplots(1,2,figsize=(9,3.7))
    for y,label in [(en,'Signal + vacuum'),(ed,'Vacuum + weak'),(et,'Honest reference')]: ax[0].plot(L,y,label=label)
    ax[0].set(xlabel='Fiber length (km)',ylabel='Single-photon X error',ylim=(0,1.04),title='(a) Upper bounds and honest reference'); ax[0].legend(fontsize=8)
    for y,label in [(rn,'Signal + vacuum'),(rd,'Vacuum + weak'),(ro,'Honest reference')]: ax[1].plot(L,y,label=label)
    ax[1].set(xlabel='Fiber length (km)',ylabel='Secret bits / emitted gate',title='(b) Asymptotic rate by estimation method'); ax[1].set_yscale('symlog',linthresh=1e-6); ax[1].legend(fontsize=8)
    save(fig,'B2_key_rate'); csvout('B2_key_rate',['L','e_true','e_no_weak','e_weak','R_no_weak','R_weak','R_ref'],zip(L,et,en,ed,rn,rd,ro))


def figure_b3():
    m,v=grid(); r=asym(m,m*v,49); i,j=np.unravel_index(r.argmax(),r.shape)
    fig,ax=plt.subplots(figsize=(6.4,3.9)); im=ax.pcolormesh(m,v,r,shading='auto')
    ax.scatter(.1,.2,marker='x',c='white',label='Baseline'); ax.scatter(m[i,j],v[i,j],facecolors='none',edgecolors='white',s=75,label='Best grid point')
    ax.set(xlabel=r'Signal intensity $\mu$',ylabel=r'Weak-to-signal ratio $\nu/\mu$',yscale='log'); ax.legend(fontsize=8); fig.colorbar(im,ax=ax,label='Secret bits / emitted gate'); save(fig,'B3_intensity')
    csvout('B3_intensity',['mu','nu','ratio','R'],zip(m.ravel(),(m*v).ravel(),v.ravel(),r.ravel()))
    return float(m[i,j]),float(m[i,j]*v[i,j]),float(r[i,j])


def figure_b4():
    L=np.arange(1,78,4); m,v=grid(); out=[]
    for l in L:
        r=asym(m,m*v,l); idx=r.argmax(); rc=asym(m,m*v,l,True); ic=rc.argmax()
        out.append([l,float(asym(*BASE,l)),r.flat[idx],m.flat[idx],(m*v).flat[idx],rc.flat[ic],m.flat[ic]])
    a=np.array(out); fig,ax=plt.subplots(1,2,figsize=(9,3.7))
    ax[0].plot(L,a[:,1],label='Fixed baseline'); ax[0].plot(L,a[:,2],label='Best grid rate'); ax[0].set(xlabel='Fiber length (km)',ylabel='Secret bits / emitted gate',yscale='log',title='(a) Rate'); ax[0].legend(fontsize=8)
    ax[1].plot(L,a[:,3],label='Distance-dependent depolarization'); ax[1].plot(L,a[:,6],'--',label='Fixed depolarization at 49 km'); ax[1].axhline(.1,ls=':',label='Baseline'); ax[1].set(xlabel='Fiber length (km)',ylabel='Best grid signal intensity',ylim=(0,1.02),title='(b) Sensitivity control'); ax[1].legend(fontsize=7)
    save(fig,'B4_distance'); csvout('B4_distance',['L','R_base','R_best','mu_best','nu_best','R_fixed_depol','mu_fixed_depol'],out)
    return a


def figure_b5():
    rng=np.random.default_rng(SEED); ns=[100000,1000000,5000000,50000000,500000000,5000000000]
    mu=.56806722689; configs=[('Baseline',.1,.02),('Small weak decoy',mu,.011361344538),('Larger weak decoy',mu,.08)]
    fig,ax=plt.subplots(1,2,figsize=(10,3.9)); rows=[]; scan=[]
    for label,m,v in configs:
        p=[]; los=[]; his=[]
        for n in ns:
            r,c=iid_proxy(m,v,49,n,rng); k=int((r>0).sum()); lo,hi=cp(k,REPS,.025); p.append(k/REPS); los.append(k/REPS-lo); his.append(hi-k/REPS); rows.append([label,m,v,n,k/REPS,np.median(r),c.mean(),lo,hi])
        ax[0].errorbar(ns,p,yerr=[los,his],marker='o',capsize=2,label=label)
    ax[0].set(xlabel='Total emitted gates',ylabel='Fraction of blocks with positive proxy',xscale='log',ylim=(-.04,1.05),title='(a) Sampling resources'); ax[0].legend(fontsize=7,loc='lower right')
    nus=np.geomspace(.003,.4,36); ax[1].plot(nus,asym(mu,nus,49),'k--',label='Asymptotic rate')
    for n in [5000000,50000000,500000000]:
        med=[]
        for v in nus:
            r,c=iid_proxy(mu,v,49,n,rng); med.append(np.median(r)); scan.append([n,mu,v,np.median(r),np.quantile(r,.1),np.quantile(r,.9),c.mean()])
        ax[1].plot(nus,med,label=f'IID median, N={n:.0e}')
    ax[1].set(xlabel=r'Weak intensity $\nu$ (fixed $\mu=0.5681$)',ylabel='Rate proxy (bits / emitted gate)',xscale='log',ylim=(0,None),title='(b) Weak-intensity trade-off'); ax[1].legend(fontsize=7)
    save(fig,'B5_sampling'); csvout('B5_sampling',['config','mu','nu','N','positive','median','joint_coverage','positive_lo95','positive_hi95'],rows); csvout('B5_scan',['N','mu','nu','median','p10','p90','joint_coverage'],scan)
    return rows,scan


def validate():
    rng=np.random.default_rng(SEED+1); n=np.arange(18); from scipy.special import factorial
    y=rng.random((2000,18)); e=rng.random((2000,18)); y[:,0]=DARK; e[:,0]=.5
    w=lambda a:np.exp(-a)*a**n/factorial(n)
    qm=y@w(.1); qn=y@w(.02); t=(y*e)@w(.02); yl=yield_lo(.1,.02,qm,qn,DARK); eu=error_up(.02,t,DARK/2,yl)
    assert np.all(yl<=y[:,1]+1e-12) and np.all(eu>=e[:,1]-1e-12)
    a=comparison(np.linspace(1,77,153)); assert np.all(a[1]<=a[2]+1e-12) and np.all(a[2]<=a[0]+1e-12) and np.all(a[0]<=a[4]+1e-12) and np.all(a[4]<=a[3]+1e-12)
    assert np.all(a[7]>=a[5]-1e-12) and np.all(a[9]<=a[10]+1e-12) and np.all(a[8]<=a[9]+1e-12)
    assert np.isclose(asym(.1,.02,49),.0007467457681384275)
    mc=[]
    for i,L in enumerate([1,49,77]): mc.extend(photon_mc(L,5_000_000,SEED+100+i))
    assert all(0<=r[5]<=r[4]<=r[3] for r in mc)
    csvout('validation_photon_mc',['L','intensity_idx','basis_idx','N','D','M','Q_exact','T_exact','z_Q','z_T'],mc)

    from scipy.optimize import minimize_scalar
    opt=minimize_scalar(lambda mu:-float(asym(mu,.002*mu,49)),bounds=(.025,1.2),method='bounded')
    assert opt.success

    hold=[]
    rng2=np.random.default_rng(SEED+987)
    for mu,nu in [(0.1,.02),(.56806722689,.011361344538),(.56806722689,.08)]:
        r,c=iid_proxy(mu,nu,49,5_000_000,rng2,reps=1000)
        hold.append([mu,nu,float((r>0).mean()),float(np.median(r)),float(c.mean())])
    csvout('validation_iid_holdout',['mu','nu','positive','median','joint_coverage'],hold)
    return {'profiles':2000,'violations':0,'explicit_photon_gates':15000000,'max_abs_z':max(abs(z) for r in mc for z in r[-2:]),'baseline_49':[float(x) for x in comparison(49)],'refined_mu_at_ratio_002':float(opt.x),'refined_rate':float(-opt.fun),'iid_holdout_1000':hold}

def main():
    figure_b1(); figure_b2(); best=figure_b3(); a=figure_b4(); rows,scan=figure_b5(); audit=validate(); audit['best_grid_49']=best; audit['distance_rows']=a[[0,12,-1]].tolist(); audit['positive_5m']=[r for r in rows if r[3]==5000000]; audit['best_scan']=[max((r for r in scan if r[0]==n),key=lambda r:r[3]) for n in [5000000,50000000,500000000]]; audit['minimum_empirical_joint_coverage']=min([r[6] for r in rows]+[r[6] for r in scan]); (OUT/'audit.json').write_text(json.dumps(audit,indent=2,default=lambda x: x.tolist())); print(json.dumps(audit,indent=2,default=lambda x: x.tolist()))

if __name__=='__main__': main()
