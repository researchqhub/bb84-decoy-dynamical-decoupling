"""Figure 2: exact Gaussian OU covariance, two calibrations.
Run from any directory: python calculate_02_phase.py
No optical/decoy parameters or random sampling enter this figure.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar

ROOT = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
TAU = 10e-6  # s
CHI_REF = 0.1
SEQUENCES = (0, 1, 2, 4, 8)
NAMES = ('No DD', 'Hahn echo', 'CPMG-2', 'CPMG-4', 'CPMG-8')


def pulse_edges(m):
    if m not in SEQUENCES:
        raise ValueError('m must belong to the tested family {0,1,2,4,8}')
    return np.r_[0., (np.arange(m)+.5)/m if m else [], 1.]


def K(x,m):
    """K = half of dimensionless OU double integral (chi = sigma^2 tau^2 K).
    Exact same segment-covariance evaluation as original integrated notebook.
    expm1 and local series avoid cancellation of the diagonal terms.
    """
    x=np.asarray(x,dtype=float)
    if np.any(~np.isfinite(x)) or np.any(x<=0):
        raise ValueError('x must be finite and positive')
    edges=pulse_edges(m)
    d=np.diff(edges)
    s=(-1.0)**np.arange(m+1)
    acc=np.zeros_like(x)
    for i,di in enumerate(d):
        t=di/x
        u=-np.expm1(-t)
        inner=np.where(t<1e-4,x*(t*t/2-t**3/6+t**4/24-t**5/120),di-x*u)
        acc += x*inner
        for j in range(i+1,len(d)):
            gap=edges[j]-edges[i+1]
            acc += s[i]*s[j]*x*x*u*(-np.expm1(-d[j]/x))*np.exp(-gap/x)
    if np.any(acc < -1e-10):
        raise ArithmeticError('negative OU variance')
    return np.maximum(acc,0)


def pz(x,m,fixed_free=True):
    amp2=CHI_REF/K(x,0) if fixed_free else CHI_REF/K(1.0,0)
    return -0.5*np.expm1(-amp2*K(x,m))


def K_ode(x,m):
    """Independent check: integrate z'=y-z/x, k'=yz by pulse segment."""
    edges=pulse_edges(m)
    state=np.zeros(2)
    for j,(a,b) in enumerate(zip(edges[:-1],edges[1:])):
        y=(-1.)**j
        sol=solve_ivp(lambda t,v: (y-v[0]/x,y*v[0]),(a,b),state,
                      method='DOP853',rtol=2e-12,atol=2e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        state=sol.y[:,-1]
    return state[1]


def main():
    (ROOT/'data').mkdir(exist_ok=True)
    # Do not change the published grid or calibration.
    X=np.logspace(-2,2,241)
    df=pd.DataFrame({'tau_c_over_tau':X})
    for m in SEQUENCES:
        df[f'fixed_free_{m}']=100*pz(X,m,True)
        df[f'fixed_amp_{m}']=100*pz(X,m,False)
    path=ROOT/'data/figure1_phase_data.csv'
    df.to_csv(path,index=False)
    ref=ROOT/'reference/figure1_phase_data.csv'
    checks={'grid_points':len(X),'sequences':list(SEQUENCES),'plotted_values':len(X)*10,
            'tau_s':TAU,'chi_ref':CHI_REF,
            'sigma_ref_rad_per_s':float(np.sqrt(CHI_REF/K(1.,0))/TAU)}
    if ref.exists():
        old=pd.read_csv(ref)
        assert list(df.columns)==list(old.columns) and df.shape==old.shape
        delta=np.abs(df.to_numpy()-old.to_numpy())
        np.testing.assert_allclose(df,old,rtol=2e-11,atol=2e-11)
        checks['reference_max_abs_difference']=float(delta.max())
        checks['reference_csv_bytes_identical']=path.read_bytes()==ref.read_bytes()
    else:
        checks['reference_comparison']='Not run: reference CSV not present'
    # Independent ODE across 61 x values, including x=1 and both endpoints.
    k_err=[]; p_err=[]
    for x in X[::4]:
        independent={m:K_ode(x,m) for m in SEQUENCES}
        for m in SEQUENCES:
            k_err.append(abs(float(K(x,m))-independent[m]))
            for fixed in (True,False):
                denom=independent[0] if fixed else K_ode_ref
                p=-0.5*np.expm1(-CHI_REF*independent[m]/denom)
                p_err.append(abs(float(pz(x,m,fixed))-p))
    checks.update(ode_K_comparisons=len(k_err),ode_probability_comparisons=len(p_err),
                  ode_max_abs_K_difference=max(k_err),ode_max_abs_probability_difference=max(p_err))
    assert max(k_err)<2e-11 and max(p_err)<2e-10
    np.testing.assert_allclose(K(X,0),X-X**2*(-np.expm1(-1/X)),rtol=1e-10,atol=1e-13)
    np.testing.assert_allclose(pz(X,0),-0.5*np.expm1(-CHI_REF),atol=1e-14)
    for m in SEQUENCES:
        np.testing.assert_allclose(pz(1,m,True),pz(1,m,False),atol=1e-15)
    assert np.all((df.iloc[:,1:]>=0)&(df.iloc[:,1:]<=50))
    assert np.all(np.diff(df[[f'fixed_free_{m}' for m in SEQUENCES]],axis=1)<=1e-10)
    checks['x1_percent']={name:float(100*pz(1,m)) for m,name in zip(SEQUENCES,NAMES)}
    checks['fixed_amplitude_endpoints_no_DD_percent']=[float(100*pz(x,0,False)) for x in (.01,100)]
    checks['fixed_amplitude_peaks']={}
    for m,name in zip(SEQUENCES[1:],NAMES[1:]):
        res=minimize_scalar(lambda logx:-100*float(pz(np.exp(logx),m,False)),bounds=(np.log(.01),np.log(100)),method='bounded')
        checks['fixed_amplitude_peaks'][name]={'x':float(np.exp(res.x)),'percent':float(-res.fun)}
    checks['all_checks_passed']=True
    (ROOT/'data/phase_checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(checks,indent=2))
    print('PASS: Figure 2 numerical checks.')

K_ode_ref=K_ode(1.0,0)
if __name__=='__main__':
    main()
