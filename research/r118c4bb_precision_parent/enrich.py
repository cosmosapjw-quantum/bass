"""Residual-driven train-shift enrichment on actual transferred finite collision graphs."""
from pathlib import Path
import sys,time,json,hashlib,numpy as np
from scipy.linalg import solve
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4az_gross_rational'
sys.path.insert(0,str(Y));from rational import graph,reference,variational,rational_basis,factor,fsolve
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def proj(H,f,Q,t):
    A=np.eye(len(f))+t*H;AQ=Q.T@A@Q;AQ=(AQ+AQ.T)*.5;u=Q@solve(AQ,Q.T@f,assume_a='pos',check_finite=False)
    lo,b=variational(A,f,u);return u,lo,b,A
def main():
 rows=[];raw={};train=[.02,.2,2.,20.];held=[.01,.1,1.,10.];target=1e-8
 a=np.load(Y/'RATIONAL.npz')
 for n in [8,16]:
  x0,*_=graph(Y/'rebase/state0/EVENT.npz',n)
  for label in ['x','x2']:
   V0=a[f'{Y.name}_{n}_{label}_Vr'];assert V0.shape[1]==32
   for st in ['state886','state1773','state1329']:
    p=D/'rebase'/st/'EVENT.npz';x,pi,C,H=graph(p,n);assert np.array_equal(x,x0);g=x if label=='x' else x*x;f=np.sqrt(pi)*(g-pi@g/pi.sum());f/=np.linalg.norm(f);m1=float(f@H@f)
    Q=np.linalg.qr(np.column_stack([f,V0[:,:31]]),mode='reduced')[0];init=Q.copy();history=[];fac_cache={};start=time.perf_counter()
    for j in range(9):
     vals=[proj(H,f,Q,t/m1) for t in train];worst=int(np.argmax([v[2] for v in vals]));u,lo,bd,A=vals[worst];history.append(dict(dim=Q.shape[1],bounds=[v[2] for v in vals],worst_shift=train[worst]))
     if bd<=target or j==8:break
     if worst not in fac_cache:fac_cache[worst]=factor(A)
     r=(f.astype(np.longdouble)-A.astype(np.longdouble)@u.astype(np.longdouble)).astype(float);v=fsolve(fac_cache[worst],r)
     for _ in range(2):v-=Q@(Q.T@v)
     norm=np.linalg.norm(v)
     if norm<1e-16:break
     Q=np.column_stack([Q,v/norm])
    cost=time.perf_counter()-start
    assert np.linalg.norm(Q.T@Q-np.eye(Q.shape[1]),ord=np.inf)<1e-9
    tt=time.perf_counter();local,fs,solves=rational_basis(H,f,m1,Q.shape[1],train);local_cost=time.perf_counter()-tt
    vals=[]
    for t in held:
     A=np.eye(len(f))+t/m1*H;_,ref=reference(A,f)
     for name,V in [('transfer_plus_f',init),('enriched',Q),('local',local)]:
      tm=time.perf_counter();u,lo,bd,_=proj(H,f,V,t/m1);elapsed=time.perf_counter()-tm
      err=abs(float(f@u)-ref['q']);assert bd>=0 and lo<=ref['lower']+ref['bound']+1e-8 and ref['lower']<=lo+bd+1e-8
      vals.append(dict(method=name,dim=V.shape[1],time_scaled=t,goal_error=err,bound=bd,reference_residual=ref['residuals'][-1],query_seconds=elapsed))
    raw[f'{st}_{n}_{label}_Q']=Q;raw[f'{st}_{n}_{label}_f']=f
    rows.append(dict(state=st,n=n,observable=label,source_sha=sha(p),train=train,held=held,training_target=target,training=history,added=Q.shape[1]-32,training_pass=max(history[-1]['bounds'])<=target,training_seconds=cost,local_seconds=local_cost,factorizations=len(fac_cache),queries=vals))
    print('ENRICH',st,n,label,Q.shape[1],max(history[-1]['bounds']),[(z['method'],z['goal_error'],z['bound']) for z in vals[-3:]],flush=True)
 np.savez_compressed(D/'ENRICH.npz',**raw)
 (D/'ENRICH.json').write_text(json.dumps(dict(scope='Actual frozen graph train-shift residual enrichment; heldout times excluded from basis; finite reference, not certified interval or live evolution. Cost includes full training projections and factors.',rows=rows,raw_sha=sha(D/'ENRICH.npz'),training_source_sha=sha(Y/'RATIONAL.npz')),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
