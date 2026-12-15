from simular_final import *
rows=[];N=10000;K=2000
for n in (0,4):
    seed=111000+n;rng=np.random.default_rng(seed);eta,z,_=B.channel(49);p=phase(1,n);tot=np.zeros((3,2,3),np.int64)
    for i in range(K):
        a=rng.choice(3,N,p=B.PI);alice=rng.integers(0,2,N);bob=rng.integers(0,2,N);ph=rng.poisson(np.array([.1,.02,0.])[a]);g=rng.binomial(ph,eta)>0;bg=(rng.random(N)<B.DARK)&~g

        pauli=rng.choice(4,N,p=[1-1.5*z,.5*z,.5*z,.5*z]);flip=np.where(alice==0,(pauli==1)|(pauli==2),((pauli==2)|(pauli==3))^(rng.random(N)<p));error=(g&flip)|(bg&(rng.random(N)<.5));same=alice==bob;idx=2*a[same]+alice[same];tot[:,:,0]+=np.bincount(idx,minlength=6).reshape(3,2);tot[:,:,1]+=np.bincount(idx,weights=(g|bg)[same],minlength=6).astype(int).reshape(3,2);tot[:,:,2]+=np.bincount(idx,weights=error[same],minlength=6).astype(int).reshape(3,2)
    for j,a in enumerate([.1,.02,0.]):
        q,tz,tx=obs(a,49,p)
        for b,t in enumerate([tz,tx]):
            s,d,m=tot[j,b];assert 0<=m<=d<=s
            rows.append([n,a,b,N,K,seed,s,d,m,q,t,d/s,m/s,(d-s*q)/np.sqrt(s*q*(1-q)),(m-s*t)/np.sqrt(s*t*(1-t))])
write('eventos_independientes',rows,'pulsos a base N K seed enviados detectados errores Q_teoria T_teoria Q_mc T_mc z_Q z_T')
print('Explicit per-window simulation: 40 million windows, 4000 blocks.',flush=True)
