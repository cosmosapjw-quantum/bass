"""Held-out rational Krylov resolvent with extended residual and variational enclosure."""
from pathlib import Path
import numpy as np,math,json,hashlib,time
from scipy.linalg import solve,cho_factor,cho_solve
from reduction_base import graph,basis
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ay_angular_budget'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def variational(A,f,u):
    A=np.asarray(A,np.longdouble);f=np.asarray(f,np.longdouble);u=np.asarray(u,np.longdouble)
    r=f-A@u
    return float(2*(f@u)-u@(A@u)),float(r@r)
def factor(A):
    scale=np.sqrt(np.diag(A));B=A/scale[:,None]/scale[None,:]
    return scale,cho_factor(B,lower=True,check_finite=False)
def fsolve(F,b):
    scale,chol=F
    return cho_solve(chol,np.asarray(b,float)/scale,check_finite=False)/scale
def reference(A,f):
    st=time.perf_counter();F=factor(A);u=fsolve(F,f).astype(np.longdouble);AL=A.astype(np.longdouble);fl=f.astype(np.longdouble)
    before=float(np.linalg.norm(np.asarray(fl-AL@u,float)));history=[before]
    for _ in range(4):
      r=fl-AL@u;u+=fsolve(F,r).astype(np.longdouble);history.append(float(np.linalg.norm(np.asarray(fl-AL@u,float))))
    q,b=variational(A,f,u)
    return u,dict(q=float(fl@u),lower=q,bound=b,residuals=history,strict=history[-1]<1e-10,seconds=time.perf_counter()-st)
def rational_basis(H,f,m1,m,shifts):
    start=time.perf_counter();F=[factor(np.eye(len(f))+s/m1*H) for s in shifts];setup=time.perf_counter()-start
    v=np.asarray(f,float)/np.linalg.norm(f);V=[];solves=0
    for i in range(min(m,len(f))):
      V.append(v.copy())
      if i+1==m:break
      v0=fsolve(F[i%len(F)],v);solves+=1;Q=np.column_stack(V)
      for _ in range(2):v0-=Q@(Q.T@v0)
      n=np.linalg.norm(v0)
      if n<1e-14:break
      v=v0/n
    return np.column_stack(V),setup,solves
def main():
    rows=[];raw={};shifts=[.02,.2,2.,20.];times=[.01,.1,1.,10.]
    for scope in [Y,D]:
      p=scope/'rebase/state0/EVENT.npz'
      for n in [8,16]:
       x,pi,C,H=graph(p,n);N=len(x)
       for label,g in [('x',x),('x2',x*x)]:
        f=np.sqrt(pi)*(g-pi@g/pi.sum());f/=np.linalg.norm(f);m1=float(f@H@f)
        E=.5*np.sum(C*(g[:,None]-g[None,:])**2)/(pi@((g-pi@g/pi.sum())**2));assert abs(m1-E)<1e-11*E
        st=time.perf_counter();Vp=basis(H,f,32);poly_setup=time.perf_counter()-st
        st=time.perf_counter();Vr,fac_s,solves=rational_basis(H,f,m1,32,shifts);rat_setup=time.perf_counter()-st
        assert np.linalg.norm(Vr.T@Vr-np.eye(Vr.shape[1]),ord=np.inf)<1e-10
        tag=f'{scope.name}_{n}_{label}';raw[tag+'_f']=f;raw[tag+'_Vr']=Vr;raw[tag+'_Vp']=Vp
        for fac in times:
         A=np.eye(N)+fac/m1*H;uref,ref=reference(A,f);raw[f'{tag}_{fac}_ref']=uref
         ans=[]
         for method,V,setup in [('polynomial',Vp,poly_setup),('rational',Vr,rat_setup)]:
          for dim in [4,8,16,32]:
           Q=V[:,:min(dim,V.shape[1])];T=Q.T@A@Q;T=(T+T.T)/2
           st=time.perf_counter();coef=solve(T,Q.T@f,assume_a='pos',check_finite=False);u=Q@coef
           sec=time.perf_counter()-st;lo,b=variational(A,f,u)
           # The reference itself has a numerical enclosure; compare bounds, not rounded subtraction alone.
           defect=float(ref['q']-lo);assert defect>=-1e-8 and lo<=ref['lower']+ref['bound']+1e-8 and ref['lower']<=lo+b+1e-8
           ans.append(dict(method=method,dimension=Q.shape[1],goal=float(f@u),variational_lower=lo,absolute_goal_error=abs(float(f@u)-ref['q']),enclosure_width=b,reference_minus_lower=defect,solve_lift_seconds=sec,setup_seconds=setup))
         rows.append(dict(graph=scope.name,source_sha=sha(p),n=n,observable=label,time_scaled=fac,t_s=fac/m1,mean_rate_s_inv=m1,reference=ref,train_shifts=shifts,rational_factor_seconds=fac_s,rational_shift_solves=solves,rational_dim=Vr.shape[1],rows=ans))
        print('RATIONAL',scope.name,n,label,[(r['time_scaled'],r['reference']['residuals'][-1],r['rows'][3]['absolute_goal_error'],r['rows'][-1]['absolute_goal_error']) for r in rows[-4:]],flush=True)
    np.savez_compressed(D/'RATIONAL.npz',**raw)
    (D/'RATIONAL.json').write_text(json.dumps(dict(scope='actual frozen finite collision resolvent, training shifts disjoint from query shifts; extended residual reference and exact arithmetic variational bound, not directed rounding or production integration. Setup and online solve/lift single shared-host timing, no stable performance claim.',rows=rows,raw_sha=sha(D/'RATIONAL.npz')),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
