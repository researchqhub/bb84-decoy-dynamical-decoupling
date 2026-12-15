from simular_final import *
from bb84_dd.integracion import thin
from scipy.optimize import brentq
ratios=np.geomspace(.01,100,65);a=[];maprows=[];reach=[];opt=[]
mu,rho=np.meshgrid(np.linspace(.02,1.2,300),np.geomspace(.002,.95,55));L=np.arange(1.,271.);z=B.channel(49)[1]
for r in ratios:
    pf=phase(r,0);u0=model(49,pf)[0]
    for n in (0,1,2,4):
        p=phase(r,n);u,R,_,_,k=model(49,p);res=u-u0-k*(p-pf);assert abs(res)<1e-14;a.append([n,r,p,u,R,k,u-u0,res])
    p4=phase(r,4);f,m=[model(L,p) for p in (pf,p4)];G=np.divide(100*(m[1]-f[1]),f[1],out=np.full(len(L),np.nan),where=f[1]>0);maprows.extend(zip([r]*len(L),L,G,f[1],m[1]));lf,lm=[brentq(lambda l:model(l,p)[2],1,270) for p in (pf,p4)];assert lm>=lf;sf,sm=[model(49,p) for p in (pf,p4)];reach.append([r,lf,lm,100*(sm[1]/sf[1]-1),100*(sm[3]/sf[3]-1)])
    for fixed in (False,True):
        for n in (0,4):
            p=phase(r,n,fixed);R=model(49,p,mu,mu*rho)[1];i=np.argmax(R);opt.append([fixed,n,r,p,mu.flat[i],rho.flat[i],thin(z,p),R.flat[i],model(49,p)[1]])
for name,rows,cols,keys in [('AB1',a,'pulsos r p raw R k delta residuo',['pulsos','r']),('AB2',maprows,'r km G Rf Rm',['r','km']),('alcance',reach,'r Lf Lm G_gate G_sim',['r']),('AB3',opt,'sigma_fija pulsos r p mu rho thin Ropt Rfija',['sigma_fija','pulsos','r'])]:
    df=pd.DataFrame(rows,columns=cols.split()).sort_values(keys);path=out/f'{name}.csv';old=pd.read_csv(path).sort_values(keys);np.testing.assert_allclose(df.to_numpy(dtype=float),old.to_numpy(dtype=float),rtol=2e-9,atol=2e-13,equal_nan=True);df.to_csv(path,index=False)
    print(name,len(df),'rows regenerated; matches previous result')
