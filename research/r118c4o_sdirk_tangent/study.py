"""Independent signed-screen SDIRK tangent + discrete flux realizability."""
from pathlib import Path
import numpy as np,json,subprocess,hashlib,os,time
from scipy.special import logsumexp
from scipy.optimize import linprog
D=Path(__file__).resolve().parent; B=D.parents[1]/'_rustcore'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def write(n,o):(D/n).write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
def main():
 import tempfile
 with tempfile.TemporaryDirectory(prefix='c4o_bass_') as tmp:
  exe=Path(tmp)/'native'
  build=['cargo','build','--release','--lib','--locked','--offline']
  t=time.monotonic();p=subprocess.run(build,cwd=B,capture_output=True,text=True,timeout=180);(D/'BUILD.log').write_text(p.stdout+p.stderr);p.check_returncode()
  lib=B/'target/release/deps/libbianchi_rustcore.rlib'
  cmd=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'native.rs'),'-o',str(exe)]
  p=subprocess.run(cmd,capture_output=True,text=True,timeout=120);(D/'BUILD.log').open('a').write(p.stdout+p.stderr);p.check_returncode()
  raw=subprocess.check_output([str(exe)],text=True,timeout=90)
  build_meta=dict(command=build,compile_command=cmd,source_sha=sha(B/'src/homogeneous_sky/mod.rs'),driver_sha=sha(D/'native.rs'),lib_sha=sha(lib),binary_sha=sha(exe),stdout_sha=hashlib.sha256(raw.encode()).hexdigest(),seconds=time.monotonic()-t)
 rays={};qs=[];rejected=[]
 for l in raw.splitlines():
  t=l.split(',')
  if t[0]=='R':rays.setdefault((float(t[2]),float(t[3])),[]).append([float(v) for v in t[5:]])
  elif t[0]=='Q':qs.append((t[1],float(t[2]),float(t[3]),np.array([float(v) for v in t[4:7]])))
  else:rejected.append(l)
 rays={k:np.array(v) for k,v in rays.items()}
 pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
 bs=np.zeros((6,3,3))
 for j,(k,l) in enumerate(pairs):bs[j,k,l]=bs[j,l,k]=1
 pack=lambda x:np.array([x[i,j] for i,j in pairs])
 g=1-1/np.sqrt(2);gain=3/(8*np.pi);rows=[]
 for tau in [.01,.1,1.]:
  z=rays[tau,0.];n=z[:,:3];w=z[:,3];X=z[:,4:13].reshape(-1,3,3);Y=z[:,13:].reshape(-1,3,3)
  P=np.eye(3)-n[:,:,None]*n[:,None,:]
  proj=lambda m: P@m@P
  avg=lambda x: np.einsum('i,ijk->jk',w,x)
  L=lambda x: gain*proj(avg(x))-x
  A=np.stack([pack(avg(proj(b))) for b in bs],axis=1)
  s=g*tau
  def be(x):
   src=np.linalg.solve(np.eye(6)-s/(1+s)*gain*A,pack(avg(x))/(1+s))
   return (x+s*gain*proj(np.einsum('i,ijk->jk',src,bs)))/(1+s)
  y1=be(X);y2=be(-np.sqrt(2)*X+(1+np.sqrt(2))*y1)
  dx=(rays[tau,.001][:,4:13]-rays[tau,-.001][:,4:13]).reshape(-1,3,3)/.002
  d1=be(dx+g*.5*L(y1));d2=be(-np.sqrt(2)*dx+(1+np.sqrt(2))*d1+g*.5*L(y2))
  tests=[]
  for eps in [.001,.0001,.00001]:
   fd=(rays[tau,eps][:,13:]-rays[tau,-eps][:,13:]).reshape(-1,3,3)/(2*eps)
   tests.append(dict(eps=eps,relative=rel(fd,d2)))
  trace=abs(float(np.trace(avg(d2-dx))))/float(np.trace(avg(X)))
  rows.append(dict(tau=tau,primal=rel(y2,Y),jvp_norm=float(np.linalg.norm(d2)),tests=tests,weighted_trace_tangent=trace,stage_residual=rel(y2-s*L(y2),-np.sqrt(2)*X+(1+np.sqrt(2))*y1)))
  assert rows[-1]['primal']<1e-12 and min(t['relative'] for t in tests)<1e-6 and trace<1e-11
 def fit(q):
  # Feasibility in finite directional convex hull, not just norm < 1.
  lp=linprog(np.zeros(len(n)),A_eq=np.vstack([np.ones(len(n)),n.T]),b_eq=np.r_[1,q],bounds=(0,None),method='highs')
  if not lp.success:return dict(feasible=False)
  lam=np.zeros(3)
  for it in range(100):
   zz=np.log(w)+n@lam;prob=np.exp(zz-logsumexp(zz));mu=prob@n;r=mu-q
   if np.linalg.norm(r)<1e-12:break
   cov=(n-mu).T@(prob[:,None]*(n-mu))
   step=np.linalg.solve(cov,r);val=logsumexp(zz)-lam@q
   for j in range(30):
    trial=lam-step*2.**(-j)
    zt=np.log(w)+n@trial;rt=np.exp(zt-logsumexp(zt))@n-q
    if logsumexp(zt)-trial@q<val or np.linalg.norm(rt)<np.linalg.norm(r):lam=trial;break
   else:break
  zz=np.log(w)+n@lam;prob=np.exp(zz-logsumexp(zz));err=float(np.linalg.norm(prob@n-q))
  return dict(feasible=True,residual=err,min_intensity=float(np.min(prob/w)),iterations=it+1,lambda_norm=float(np.linalg.norm(lam)),converged=err<1e-10)
 flux=[]
 for fam,scale,shear,q in qs:
  flux.append(dict(family=fam,scale=scale,shear=shear,q=q.tolist(),q_norm=float(np.linalg.norm(q)),p1_min=float(np.min(1+3*n@q)),**fit(q)))
 assert all(not x['feasible'] or x['converged'] for x in flux),[x for x in flux if x['feasible'] and not x['converged']]
 np.savez_compressed(D/'NATIVE_SCREENS.npz',**{f't{t:g}_p{p:+g}':a for (t,p),a in rays.items()})
 write('RESULT.json',dict(main=rows,independent=flux,native_rejected=rejected,build=build_meta,scope='source native SDIRK fixed quadrature rest-electron signed screen/input/depth tangent; separate positive discrete flux initialization (not evolution).'))
 print(json.dumps(dict(main=rows,flux_cases=len(flux),negative_p1=sum(x['p1_min']<0 for x in flux),feasible=sum(x['feasible'] for x in flux),rejected=len(rejected)),indent=2))
if __name__=='__main__':main()
