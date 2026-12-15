import argparse
from simular_final import *
from bb84_dd.integracion import stim_counts
p=argparse.ArgumentParser();p.add_argument('--K',type=int,default=1);p.add_argument('--N',type=int,default=200_000_000);p.add_argument('--seed',type=int,default=80401);args=p.parse_args();rows=[]
for n in (0,1,2,4):
    for i,r in enumerate(np.geomspace(.01,100,5)):
        for j in range(args.K):
            seed=args.seed+100000*n+args.K*i+j;c,u,R=stim_counts(r,n,args.N,seed);rows.append([n,r,j,args.N,seed,float(u),float(R)])
write('Stim_nuevo',rows,'pulsos r replica N seed u R');print('Real Stim completed:',len(rows),'blocks')
