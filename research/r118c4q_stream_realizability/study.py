"""Native streaming RK4 tangent + actual tilted collision, adaptive angular realizability."""
from pathlib import Path
import numpy as np,subprocess as sp,tempfile,hashlib,json,importlib.util
from scipy.special import logsumexp
from scipy.optimize import linprog
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore';prior=D.parent/'r118c4p_tilt_moments'
spec=importlib.util.spec_from_file_location('prior',prior/'study.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def feat(n):return np.c_[n,n[:,0]**2-n[:,2]**2,n[:,1]**2-n[:,2]**2,n[:,0]*n[:,1],n[:,0]*n[:,2],n[:,1]*n[:,2]]
def fit(n,w,t):
 F=feat(n);w=w/w.sum();K=len(n);A=np.vstack([np.ones(K),F.T])
 lp=linprog(np.r_[np.zeros(K),-1.],A_ub=np.c_[-np.eye(K),w],b_ub=np.zeros(K),A_eq=np.c_[A,np.zeros(9)],b_eq=np.r_[1,t],bounds=[(0,None)]*K+[(0,1)],method='highs')
 if not lp.success:return dict(feasible=False,lp_status=lp.status)
 l=np.zeros(8);it=0
 for it in range(150):
  z=np.log(w)+F@l;q=np.exp(z-logsumexp(z));mu=q@F;r=mu-t;H=(F-mu).T@(q[:,None]*(F-mu))
  if np.linalg.norm(r)<1e-10:break
  step=np.linalg.solve(H,r)
  for j in range(50):
   trial=l-step*2.**(-j);z=np.log(w)+F@trial;qq=np.exp(z-logsumexp(z))
   if np.linalg.norm(qq@F-t)<np.linalg.norm(r):l=trial;break
  else:break
 z=np.log(w)+F@l;q=np.exp(z-logsumexp(z));err=float(np.linalg.norm(q@F-t))
 return dict(feasible=True,margin=float(lp.x[-1]),residual=err,minimum_probability=float(q.min()),hessian_condition=float(np.linalg.cond(H)),converged=err<1e-8)
def main():
 with tempfile.TemporaryDirectory(prefix='c4q_bass_') as tmp:
  exe=Path(tmp)/'native';cmd=['cargo','build','--release','--lib','--locked','--offline'];p=sp.run(cmd,cwd=B,capture_output=True,text=True,timeout=180);(D/'BUILD.log').write_text(p.stdout+p.stderr);p.check_returncode();lib=B/'target/release/deps/libbianchi_rustcore.rlib'
  cmd2=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'native.rs'),'-o',str(exe)];sp.run(cmd2,check=True,timeout=120);raw=sp.check_output([str(exe)],text=True,timeout=60)
  meta=dict(native_sha=sha(D/'native.rs'),hierarchy_sha=sha(B/'src/kinetic/lie_hierarchy.rs'),prior_sha=sha(prior/'study.py'),binary_sha=sha(exe),compile=cmd2)
 a={};counts={}
 for l in raw.splitlines():
  z=l.split(',');k=(int(z[0]),float(z[1]),int(z[2]));a.setdefault(k,[]).append([float(v) for v in z[5:]]);counts[k[0]]=int(z[3])
 a={k:np.array(v) for k,v in a.items()};rows=[]
 for c in [0,1]:
  z=a[c,0.,0];n=z[:,:3];w=z[:,3];X=a[c,0.,2][:,4:].reshape(-1,3,3);dX=a[c,0.,3][:,4:].reshape(-1,3,3)
  v=.15*c;Y,dY=m.cell(n,w,X,dX,.3,.1,np.array([v,-.3*v,0.]),np.array([.12,.03,.07]))
  primal=[rel(X,z[:,4:].reshape(-1,3,3)),rel(Y,a[c,0.,1][:,4:].reshape(-1,3,3))]
  tests=[]
  for ep in [.001,.0001,.00001]:
   f=[(a[c,ep,k][:,4:]-a[c,-ep,k][:,4:]).reshape(-1,3,3)/(2*ep) for k in [0,1]]
   tests.append(dict(eps=ep,stream_relative=rel(f[0],dX),composed_relative=rel(f[1],dY)))
  row=dict(case=c,substeps=counts[c],primal=primal,tests=tests,stream_tangent_norm=float(np.linalg.norm(dX)),collision_tangent_norm=float(np.linalg.norm(dY)))
  assert max(primal)<1e-12 and min(t['stream_relative'] for t in tests)<1e-7 and min(t['composed_relative'] for t in tests)<1e-6,row
  rows.append(row)
 adapt=[]
 for k,u in enumerate([np.array([0.,0.,1.]),np.array([.4,.7,.2]),np.array([.2,-.3,.9]),np.array([1.,1.,1.])]):
  u=u/np.linalg.norm(u)
  for delta in [.1,.01,.001]:
   target=(1-delta)*feat(u[None,:])[0] # isotropic means of all 8 features zero
   old=fit(n,w,target);en=np.r_[n,u[None,:],-u[None,:]];ew=np.r_[w/w.sum(),.01,.01];new=fit(en,ew,target)
   # Explicit witness: native exact isotropic quadrature + directed atom.
   wt=np.r_[delta*w/w.sum(),1-delta,0.];witness=float(np.linalg.norm(wt@feat(en)-target));assert witness<1e-12 and new['feasible'] and new['converged'],new
   adapt.append(dict(direction=k,delta=delta,original=old,enriched=new,witness_residual=witness))
 np.savez_compressed(D/'SCREENS.npz',**{f'{c}_{p:+g}_{j}':v for (c,p,j),v in a.items()})
 (D/'RESULT.json').write_text(json.dumps(dict(main=rows,adaptive=adapt,meta=meta,scope='native fixed-subdivision RK4 streaming derivative + tilted collision JVP, no postcollision harmonic absorption or external owner; finite adaptive beam-direction moment enrichment'),indent=2,allow_nan=False)+'\n')
 print(json.dumps(dict(main=rows,adaptive=adapt),indent=2))
if __name__=='__main__':main()
