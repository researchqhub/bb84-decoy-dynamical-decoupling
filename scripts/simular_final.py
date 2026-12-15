from pathlib import Path
import sys,types,numpy as np,pandas as pd
from scipy.stats import binom
root=Path(__file__).resolve().parents[1];out=root/'results/integrated_model'
pkg=types.ModuleType('bb84_dd');pkg.__path__=[str(root/'src/bb84_dd')];sys.modules['bb84_dd']=pkg
from bb84_dd.integracion import B,phase,model,obs,blocks

def write(name,rows,cols):
    pd.DataFrame(rows,columns=cols.split()).to_csv(out/f'{name}.csv',index=False)

def sample_plugin(N,K,r,n,seed):
    rng=np.random.default_rng(seed)
    sizes=rng.multinomial(N,np.r_[np.repeat(B.PI*.25,2),.5],size=K)[:,:6].reshape(K,3,2)
    q,tz,tx=obs(np.array([.1,.02,0]),49,phase(r,n));t=np.stack((tz,tx),axis=1);q=q[:,None]
    det=rng.binomial(sizes,q);err=rng.binomial(det,t/q)
    assert np.all((err<=det)&(det<=sizes)) and np.all(sizes>0)
    qhat,that=det/sizes,err/sizes
    y=B.yield_lo(.1,.02,qhat[:,0],qhat[:,1],qhat[:,2]);u=B.error_up(.02,that[:,1,1],that[:,2,1],y[:,1]);R=B.rate(.1,y[:,0],u,qhat[:,0,0],np.divide(that[:,0,0],qhat[:,0,0],out=np.full(K,.5),where=qhat[:,0,0]>0))
    return u,R,sizes,det,err

def main():
    rows=[];raw=[];K=2000;N=200_000_000
    for n in (0,1,2,4):
        for i,r in enumerate(np.geomspace(.01,100,5)):
            seed=62000+n*100+i;u,R,s,d,m=sample_plugin(N,K,r,n,seed);theory=model(49,phase(r,n));rows.append([n,r,N,K,seed,theory[0],theory[1],u.mean(),R.mean(),u.std(ddof=1),R.std(ddof=1),*np.quantile(u,[.025,.975]),*np.quantile(R,[.025,.975])]);raw.append(np.stack((s,d,m),axis=-1))
    write('AB1_MC',rows,'pulsos r N K seed u R uMC RMC sd_u sd_R u_lo u_hi R_lo R_hi');np.savez_compressed(out/'AB1_MC_counts.npz',counts=np.array(raw),intensities=[.1,.02,0],bases=['Z','X']);print('AB1: 40000 blocks, exact counts, not Stim.',flush=True)
    rows=[];scan=[];confirm=[];K=4000
    for n in (0,4):
        p=phase(1,n)
        for i,N in enumerate(np.geomspace(2e5,5e7,22).astype(int)):
            seed=72000+n*100+i;rates,c=blocks(.568,.08,p,int(N),K,seed);k=int((rates>0).sum());lo,hi=B.cp(k,K,.025);slo,_=B.cp(k,K,.05/44);rows.append([n,N,K,seed,k,k/K,lo,hi,slo,c.mean(),np.median(rates)])
        print('AB4 sequence',n,'finished',flush=True)
        for i,nu in enumerate(np.linspace(.015,.22,42)):
            seed=83000+n*100+i;rates,c=blocks(.568,nu,p,10_000_000,K,seed);scan.append([n,nu,K,seed,np.median(rates),*np.quantile(rates,[.1,.9]),c.mean()])
        K2=16000
        for i,nu in enumerate([.085,.09,.095,.1,.105]):
            seed=95000+n*10+i;rates,_=blocks(.568,nu,p,10_000_000,K2,seed);ordered=np.sort(rates);j=int(binom.ppf(.025,K2,.5));confirm.append([n,nu,K2,seed,ordered[j-1],np.median(rates),ordered[K2-j]])
    write('AB4',rows,'pulsos N K seed positivos F lo hi lo_simultaneo cobertura mediana');write('weak',scan,'pulsos nu K seed mediana p10 p90 cobertura');write('confirmacion',confirm,'pulsos nu K seed lo med hi');print('AB4: 176000 + 336000 + 160000 independent blocks.',flush=True)
if __name__=='__main__':main()
