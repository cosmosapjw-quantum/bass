"""Independent late-memory measurement and reusable two-component transfer.
The high-precision basis is copied from the parent-verified analytic comparator,
not obtained from this script's ODE integration.
"""
from pathlib import Path
import json, hashlib, time
import numpy as np
import mpmath as mp
from scipy.integrate import solve_ivp
from hypergeometric_basis import basis
D=Path(__file__).resolve().parent
mp.mp.dps=60
def value(f,y0,y,v0=(1,0)):
    z=mp.lu_solve(basis(mp.mpf(str(f)),mp.mpf(str(y0))),mp.matrix(v0))
    v=basis(mp.mpf(str(f)),mp.mpf(str(y)))*z
    assert max(abs(mp.im(x)) for x in v)<mp.mpf('1e-45')
    return np.array([float(mp.re(x)) for x in v])
def rhs(t,v,f):
    y=np.exp(t)
    return np.array([v[1],-1.6*f*v[0]/(1+y)-(2+3*y)*v[1]/(2*(1+y))])
def rk4(f,y0,y1,v0,N):
    a,b=np.log(y0),np.log(y1);dt=(b-a)/N;v=np.array(v0,float)
    for i in range(N):
        t=a+i*dt;k1=rhs(t,v,f);k2=rhs(t+dt/2,v+dt*k1/2,f)
        k3=rhs(t+dt/2,v+dt*k2/2,f);k4=rhs(t+dt,v+dt*k3,f)
        v+=dt*(k1+2*k2+2*k3+k4)/6
    return v
def main():
    start=time.perf_counter();rows=[]
    for ff in [.01,.1,.15625,.4089135831658588,1.]:
        ys=np.logspace(3,7,5);ref=np.array([value(ff,100.,y) for y in ys])
        p_inf=value(ff,100.,1e14)[0]
        ratio=ref[:,1]*ys/(-3.2*ff*p_inf)
        exponent=-np.diff(np.log(abs(ref[:,1]/ys)))/np.diff(np.log(ys))
        sol=solve_ivp(lambda t,v:rhs(t,v,ff),[np.log(100.),np.log(1e7)],[1.,0.],
                      t_eval=np.log(ys),method='DOP853',rtol=5e-14,atol=5e-16)
        assert sol.success
        err=float(np.max(abs(sol.y.T-ref)));assert err<2e-11
        rows.append(dict(f=ff,y=ys.tolist(),state_psi_sigma=ref.tolist(),psi_infinity_estimate=p_inf,
            sigma_memory_coefficient_ratio=ratio.tolist(),relative_shear_decay_exponent=exponent.tolist(),
            dop853_absolute_error=err,nfev=sol.nfev))
    ff=.4089135831658588;y0=1e-6;y1=1e7;v0=[.7,.2];ref=value(ff,y0,y1,v0)
    convergence=[]
    for N in [128,256,512,1024]:
        got=rk4(ff,y0,y1,v0,N);err=float(np.linalg.norm(got-ref))
        convergence.append(dict(steps=N,endpoint=got.tolist(),error_l2=err))
    for a,b in zip(convergence,convergence[1:]): b['observed_order']=float(np.log2(a['error_l2']/b['error_l2']))
    assert all(3.5<v['observed_order']<4.5 for v in convergence[1:])
    transfer=[];arrays={}
    for fs in ['0','0.01','0.15625','0.4089135831658588','1']:
        f=mp.mpf(fs);startB=basis(f,mp.mpf('0.001'))
        for ys in ['0.034','1','10','10000']:
            y=mp.mpf(ys);M=basis(f,y)*startB**-1
            assert max(abs(mp.im(z)) for z in M)<mp.mpf('1e-45')
            mat=np.array([[float(mp.re(M[i,j])) for j in range(2)] for i in range(2)])
            k0=1e-6/1.001;k=float(y*y/(1+y));normalized=mat*k0/k
            transfer.append(dict(f=float(f),y=float(y),psi_sigma_matrix=mat.tolist(),
                curvature_normalized_matrix=normalized.tolist(),
                curvature_normalized_infinity_norm=float(np.max(np.sum(abs(normalized),axis=1)))))
            arrays[f'f{fs}_y{ys}']=mat
    np.savez_compressed(D/'TRANSFER.npz',**arrays)
    out=dict(scope='Prescribed leading-curvature massless-neutrino scalar ODE only; generic matter-memory and reusable exact2F1 transfer',
        assertion_tested='5 generic-memory starts at y100,psi1,sigma0;5 late samples through1e7. One full-transition RK4 order study.20 analytic transfer matrices.',
        basis_source_sha256=hashlib.sha256((D/'hypergeometric_basis.py').read_bytes()).hexdigest(),
        matter_memory=rows,convergence=convergence,transfer=transfer,wall_seconds=time.perf_counter()-start,
        claim='SCOPED_NUMERICALLY_CHECKED; asymptotic derivation in THEORY.md; matrices are finite high-precision evaluations')
    (D/'REGULAR_MEMORY.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'memory':[{k:v for k,v in r.items() if k in ['f','sigma_memory_coefficient_ratio','relative_shear_decay_exponent','dop853_absolute_error']} for r in rows],'convergence':convergence,'wall':out['wall_seconds']},indent=2))
if __name__=='__main__':main()
