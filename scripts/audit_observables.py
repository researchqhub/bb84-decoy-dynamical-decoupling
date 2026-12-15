import sys, types, importlib.util
from pathlib import Path
import numpy as np, pandas as pd
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.stats import binom
ROOT=Path(__file__).resolve().parents[1]

pkg=types.ModuleType('bb84_dd');pkg.__path__=[str(ROOT/'src/bb84_dd')];sys.modules['bb84_dd']=pkg
from bb84_dd.integracion import B,phase,model,obs,thin,blocks
from bb84_dd import ou
OUT=ROOT/'results/integrated_model'
def read(x):return pd.read_csv(OUT/f'{x}.csv')
def close(a,b):np.testing.assert_allclose(a,b,rtol=2e-9,atol=2e-13,equal_nan=True)

for r in (.01,.1,1,10,100):
    tc=10*r; sig=ou.sigma_for_free_chi(10,tc)
    for n in (0,1,2,4):
        t=np.r_[0, (np.arange(n)+.5)*10/max(n,1),10]; lengths=np.diff(t)
        chi=0.
        for i,d in enumerate(lengths):
            chi+=quad(lambda x:tc*(-np.expm1(-x/tc)),0,d,epsabs=1e-13)[0]
            for j in range(i):
                chi+=(-1)**(i+j)*quad(lambda x:tc*np.exp(-(x-t[j+1])/tc)*(-np.expm1(-lengths[j]/tc)),t[i],t[i+1],epsabs=1e-13)[0]
        close(phase(r,n),-.5*np.expm1(-sig**2*chi))
print('OU: 20 independent quadrature checks passed')
a=read('AB1')
for row in a.itertuples():
    p=phase(row.r,row.pulsos);u,R,S,ri,k=model(49,p);uf=model(49,phase(row.r,0))[0]
    close([p,u,R,k,u-uf],[row.p,row.raw,row.R,row.k,row.delta]);close(u-uf,k*(p-phase(row.r,0)))
print('AB1:',len(a),'rows reproduced; max archived residual',abs(a.residuo).max())
a=read('AB2'); reach=read('alcance')
for r,group in a.groupby('r'):
    f,m=[model(group.km.to_numpy(),phase(r,n))[1] for n in (0,4)]
    close(f,group.Rf);close(m,group.Rm);close(np.divide(100*(m-f),f,out=np.full_like(f,np.nan),where=f>0),group.G)
for row in reach.itertuples():
    for n,v in [(0,row.Lf),(4,row.Lm)]:
        p=phase(row.r,n);close(brentq(lambda l:model(l,p)[2],1,270),v)
        L=np.linspace(0,270,2701); assert np.count_nonzero(np.diff(model(L,p)[2]>0))==1
print('AB2:',len(a),'rows,',len(reach)*2,'roots and sampled sign changes checked')
a=read('AB3');mu,rho=np.meshgrid(np.linspace(.02,1.2,300),np.geomspace(.002,.95,55))
for row in a.itertuples():
    p=phase(row.r,row.pulsos,row.sigma_fija);R=model(49,p,mu,mu*rho)[1];i=np.argmax(R)
    close([p,mu.flat[i],rho.flat[i],R.flat[i],thin(B.channel(49)[1],p)],[row.p,row.mu,row.rho,row.Ropt,row.thin])
print('AB3:',len(a),'grid optima reproduced')
a=read('contadores');st=read('Stim');maxz=0
for (n,r),g in a.groupby(['pulsos','r']):
    x=g.sort_values(['a','base'],ascending=[False,True]);N,D,M=[x[c].to_numpy().reshape(3,2) for c in ['N','D','M']];assert np.all((M<=D)&(D<=N));q,t=D/N,M/N;y=B.yield_lo(.1,.02,q[0],q[1],q[2]);u=B.error_up(.02,t[1,1],t[2,1],y[1]);R=B.rate(.1,y[0],u,q[0,0],t[0,0]/q[0,0]);row=st[(st.pulsos==n)&np.isclose(st.r,r)].iloc[0];close([u,R],[row.uMC,row.RMC]);
    for aa,nn,dd,mm in zip([.1,.02,0],N,D,M):
        qq,tz,tx=obs(aa,49,phase(r,n));pr=np.array([tz,tx]);maxz=max(maxz,np.max(abs(dd-nn*qq)/np.sqrt(nn*qq*(1-qq))),np.max(abs(mm-nn*pr)/np.sqrt(nn*pr*(1-pr))))
print('Stim: 20 archived point estimators reconstructed, max marginal count z-score',maxz,'(not new Stim execution)')
for N in (1,100):
    k=np.arange(N+1);lo,hi=B.cp(k,N)
    for p in (0,.02,.5,1): assert binom.pmf(k,N,p)[(lo<=p)&(p<=hi)].sum()>=1-2*B.TAIL-1e-12
print('CP: 8 binomial coverage checks passed')
