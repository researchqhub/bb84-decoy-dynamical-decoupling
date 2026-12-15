from simular_final import *
from bb84_dd import ou
rows=[]
for n in (0,4):
    for i,nu in enumerate([.08,.11,.115,.12]):
        seed=96000+n*100+i;K=16000;rates,_=blocks(.568,nu,phase(1,n),10_000_000,K,seed);a=np.sort(rates);j=int(binom.ppf(.025,K,.5));rows.append([n,nu,K,seed,a[j-1],np.median(rates),a[K-j]])
f=out/'confirmacion.csv';old=pd.read_csv(f);new=pd.DataFrame(rows,columns=old.columns);old=old[~old.nu.isin([.08,.11,.115,.12])];pd.concat([old,new]).sort_values(['pulsos','nu']).to_csv(f,index=False)
print('Additional confirmation: 128000 blocks.',flush=True)
rows=[]
for n in (0,1,2,4):
    noise=ou.calibrated_noise(10,10);x=ou.simulate_ou_coherence(10,noise,n,n_traj=20000,n_steps=2000,seed=17000+n);rows.append({'pulsos':n,'n_traj':20000,'n_steps':2000,'seed':17000+n,**x,'p_mc':(1-x['W_mc'])/2,'p_exact':phase(1,n),'z_W':(x['W_mc']-x['W_exact'])/x['W_se']})
pd.DataFrame(rows).to_csv(out/'OU_trayectorias.csv',index=False);print('OU: 80000 trajectories, 2000 steps each.',flush=True)
