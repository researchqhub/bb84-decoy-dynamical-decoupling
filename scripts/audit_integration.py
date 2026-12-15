from simular_final import *
import subprocess
subprocess.run([sys.executable,str(root/'scripts/audit_observables.py')],check=True)

def read(s):return pd.read_csv(out/f'{s}.csv')
def eq(a,b):np.testing.assert_allclose(a,b,rtol=2e-9,atol=2e-13)
a=read('AB1_MC');raw=np.load(out/'AB1_MC_counts.npz')['counts'];assert len(a)==len(raw)==20
for row,x in zip(a.itertuples(),raw):
    N,D,M=x.transpose(3,0,1,2);assert np.all((M<=D)&(D<=N)) and np.all(N>0) and np.all(N.sum((1,2))<=row.N);q,t=D/N,M/N;y=B.yield_lo(.1,.02,q[:,0],q[:,1],q[:,2]);u=B.error_up(.02,t[:,1,1],t[:,2,1],y[:,1]);R=B.rate(.1,y[:,0],u,q[:,0,0],np.divide(t[:,0,0],q[:,0,0],out=np.full(len(q),.5),where=q[:,0,0]>0));eq([u.mean(),R.mean(),u.std(ddof=1),R.std(ddof=1),*np.quantile(u,[.025,.975]),*np.quantile(R,[.025,.975])],[row.uMC,row.RMC,row.sd_u,row.sd_R,row.u_lo,row.u_hi,row.R_lo,row.R_hi]);eq([row.u,row.R],model(49,phase(row.r,row.pulsos))[:2])
print('40,000 AB1 block estimators reconstructed from raw counters')
s=read('AB4');assert len(s)==44
for row in s.itertuples():
    eq(row.F,row.positivos/row.K);eq([row.lo,row.hi],B.cp(row.positivos,row.K,.025));eq(row.lo_simultaneo,B.cp(row.positivos,row.K,.05/44)[0])
for n,g in s.groupby('pulsos'):
    row=g[g.lo_simultaneo>=.9].iloc[0];rates,c=blocks(.568,.08,phase(1,int(n)),int(row.N),int(row.K),int(row.seed));eq([(rates>0).sum(),c.mean(),np.median(rates)],[row.positivos,row.cobertura,row.mediana]);print('AB4 threshold reproduced:',n,int(row.N),row.F,row.lo_simultaneo)
for fn,col,seedcol in [('weak','mediana','seed'),('confirmacion','med','seed')]:
    for n,g in read(fn).groupby('pulsos'):
        row=g.loc[g[col].idxmax()];rates,_=blocks(.568,row.nu,phase(1,int(n)),10_000_000,int(row.K),int(row[seedcol]));eq(np.median(rates),row[col]);print(fn,'peak reproduced:',n,row.nu,row[col])
o=read('OU_trayectorias');eq(o.p_exact,[phase(1,int(n)) for n in o.pulsos]);eq(o.p_mc,(1-o.W_mc)/2);print('OU trajectory maximum standardized discrepancy',abs(o.z_W).max())
x=read('eventos_independientes');assert np.all((x.errores<=x.detectados)&(x.detectados<=x.enviados));print('Explicit event simulation max marginal standardized discrepancy',x[['z_Q','z_T']].abs().max().max())
print('All final audit checks passed (does not execute Stim).')
