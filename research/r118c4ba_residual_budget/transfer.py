"""Rational basis transfer on actual held-out thermodynamic graphs."""
from pathlib import Path
import json,hashlib,time,numpy as np
from scipy.linalg import solve
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4az_gross_rational'
import sys;sys.path.insert(0,str(Y))
from rational import reference,rational_basis,variational,graph
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 a=np.load(Y/'RATIONAL.npz');states=['state886','state1773','state1329'];rows=[];raw={}
 for n in [8,16]:
  x0,_,_,_=graph(Y/'rebase/state0/EVENT.npz',n)
  for label in ['x','x2']:
   V0=a[f'{Y.name}_{n}_{label}_Vr'];assert V0.shape[1]==32
   for st in states:
    p=Y/'rebase'/st/'EVENT.npz';x,pi,C,H=graph(p,n);assert np.array_equal(x,x0);g=x if label=='x' else x*x
    f=np.sqrt(pi)*(g-pi@g/pi.sum());f/=np.linalg.norm(f);m1=float(f@H@f)
    t0=time.perf_counter();Vlocal,fac_s,solves=rational_basis(H,f,m1,32,[.02,.2,2.,20.]);setup=time.perf_counter()-t0
    t0=time.perf_counter();Vadapt=np.linalg.qr(np.column_stack([f,V0[:,:31]]),mode='reduced')[0];asetup=time.perf_counter()-t0
    raw[f'{st}_{n}_{label}_Vlocal']=Vlocal;raw[f'{st}_{n}_{label}_f']=f;raw[f'{st}_{n}_{label}_Vadapt']=Vadapt
    for method,V,basecost in [('transfer',V0,0.),('transfer_plus_f',Vadapt,asetup),('local',Vlocal,setup)]:
     for dim in [4,8,16,32]:
      Q=V[:,:dim];start=time.perf_counter();HQ=H@Q;Hr=Q.T@HQ;Hr=(Hr+Hr.T)/2;fr=Q.T@f
      proj=time.perf_counter()-start
      for fac in [.01,.1,1.,10.]:
       tau=fac/m1;A=np.eye(len(x))+tau*H
       # Reference cached once per case and time.
       key=(st,n,label,fac)
       if key not in refs:_,refs[key]=reference(A,f)
       ref=refs[key]
       start=time.perf_counter()
       coeff=solve(np.eye(dim)+tau*Hr,fr,assume_a='pos',check_finite=False);goal=float(fr@coeff);online=time.perf_counter()-start
       start=time.perf_counter();u=Q@coeff;lo,b=variational(A,f,u);cert=time.perf_counter()-start
       assert np.isfinite(goal) and b>=0 and lo<=ref['lower']+ref['bound']+1e-8 and ref['lower']<=lo+b+1e-8
       rows.append(dict(state=st,n=n,observable=label,method=method,dimension=dim,time_scaled=fac,mean_rate=m1,goal=goal,goal_error=abs(goal-ref['q']),reference_residual=ref['residuals'][-1],variational_lower=lo,residual_width=b,setup_s=basecost,projection_s=proj,online_s=online,full_residual_s=cert,source_sha=sha(p),reference_q=ref['q']))
    print('TRANSFER',st,n,label,[(v['method'],v['goal_error']) for v in rows[-48:] if v['dimension']==32 and v['time_scaled']==10],flush=True)
 np.savez_compressed(D/'TRANSFER.npz',**raw)
 (D/'TRANSFER.json').write_text(json.dumps(dict(scope='Frozen actual state0 basis, three distinct held-out thermodynamic source graphs. Same x grid, recompute Pi, H and f for each. Local/transfer/transfer+f at equal dimension; full residual evaluation cost charged separately. Not time-dependent evolution or continuum bounds.',training_sha=sha(Y/'RATIONAL.npz'),rows=rows,raw_sha=sha(D/'TRANSFER.npz')),indent=2,allow_nan=False)+'\n')
refs={}
if __name__=='__main__':main()
