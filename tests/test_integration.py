import numpy as np
from scipy.stats import binom
from bb84_dd.integracion import phase,model,B,thin,obs,stim_counts,blocks

def test_invariance_and_hinge():
    for L in (10,49,120):
        for r in (.03,1,30):
            p0,p=phase(r,0),phase(r,4)
            for a in (.1,.02,0):
                assert np.allclose(obs(a,L,p)[:2],obs(a,L,p0)[:2],rtol=0,atol=0)
            u,_,_,_,k=model(L,p)
            assert abs(u-model(L,p0)[0]-k*(p-p0))<1e-13

def test_rate_and_rescue():
    p0,p=phase(1,0),phase(1,4)
    u,R,_,_,_=model(49,p)
    uf,Rf,*_=model(49,p0)
    yl=B.yield_lo(.1,.02,obs(.1,49,p)[0],obs(.02,49,p)[0],B.DARK)
    assert np.isclose(R-Rf,.2*.1*np.exp(-.1)*yl*(B.h(uf)-B.h(u)))
    assert model(140,p0)[1]==0<model(140,p)[1]

def test_lambert():
    z=B.channel(49)[1]
    for n in (0,4):
        p=phase(1,n);m=thin(z,p)
        assert np.isclose((1-m)*np.exp(-m)*(1-B.h(z+(1-2*z)*p)),B.F*B.h(z))

def test_intervals_and_blocks():
    for n in (1,100):
        k=np.arange(n+1);lo,hi=B.cp(k,n)
        for p in (0,.02,.5,1):
            assert binom.pmf(k,n,p)[(lo<=p)&(p<=hi)].sum()>=1-2*B.TAIL-1e-12
    rates,c=blocks(.568,.08,phase(1,4),10_000_000,1000,6643)
    assert c.mean()>.978 and np.median(rates)>0

def test_stim_against_observables():
    for n in (0,4):
        c,_,_=stim_counts(1,n,40_000_000,791+n)
        for j,a in enumerate((.1,.02,0)):
            q,tz,tx=obs(a,49,phase(1,n))
            for b,t in enumerate((tz,tx)):
                size,d,m=c[j,b]
                for k,pr in [(d,q),(m,t)]:
                    assert abs(k-size*pr)<5*np.sqrt(size*pr*(1-pr))+1
