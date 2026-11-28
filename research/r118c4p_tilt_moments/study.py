"""Tilted two-cell SDIRK directional chain and tensor moment realizability."""
from pathlib import Path
import numpy as np, subprocess as sp, tempfile, hashlib, json, time
from scipy.special import logsumexp
from scipy.optimize import linprog
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore';prev=D.parent/'r118c4o_sdirk_tangent'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def outer(a,b):return a[..., :,None]*b[...,None,:]
def boost(n,dn,b,db):
 g=(1-b@b)**(-.5);dg=g**3*(b@db);k=g*g/(1+g);dk=g*(2+g)/(1+g)**2*dg
 z=n@b;dz=dn@b+n@db;D=g*(1-z);dD=dg*(1-z)-g*dz
 Q=k*z-g;dQ=dk*z+k*dz-dg;e=(n+Q[:,None]*b)/D[:,None]
 de=(dn+dQ[:,None]*b+Q[:,None]*db-e*dD[:,None])/D[:,None]
 f=k*b+g*e;df=dk*b+k*db+dg*e+g*de
 J=np.eye(3)+outer(f,b);dJ=outer(df,b)+outer(f,db)
 return e,de,J,dJ,D,dD
def congr(J,dJ,X,dX,D,dD):
 Z=J@X@J.transpose(0,2,1);dZ=dJ@X@J.transpose(0,2,1)+J@dX@J.transpose(0,2,1)+J@X@dJ.transpose(0,2,1)
 return D[:,None,None]**4*Z,D[:,None,None]**4*dZ+4*(D**3*dD)[:,None,None]*Z
pairs=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
basis=np.zeros((6,3,3))
for j,(k,l) in enumerate(pairs):basis[j,k,l]=basis[j,l,k]=1
pack=lambda x:np.array([x[i,j] for i,j in pairs])
def cell(n,w,X,dX,tau,dtau,b,db):
 e,de,J,dJ,d,dd=boost(n,np.zeros_like(n),b,db);R,dR=congr(J,dJ,X,dX,d,dd)
 W=w/d**2;dW=-2*W*dd/d;P=np.eye(3)-outer(e,e);dP=-outer(de,e)-outer(e,de)
 avg=lambda wt,z:np.einsum('i,ijk->jk',wt,z)
 gamma=1-1/np.sqrt(2);s=gamma*tau;ds=gamma*dtau;T=1/(1+s*d);dT=-T*T*(ds*d+s*dd);G=3/(8*np.pi)*(1-T);dG=-3/(8*np.pi)*dT
 def pr(U):return P@U@P
 def dpr(U):return dP@U@P+P@U@dP
 A=np.eye(6)-np.stack([pack(avg(W*G,pr(U))) for U in basis],axis=1)
 dA=-np.stack([pack(avg(dW*G+W*dG,pr(U))+avg(W*G,dpr(U))) for U in basis],axis=1)
 def solve(Y,dY):
  rhs=pack(avg(W*T,Y));drhs=pack(avg(dW*T+W*dT,Y)+avg(W*T,dY))
  S=np.linalg.solve(A,rhs);dS=np.linalg.solve(A,drhs-dA@S)
  U=np.einsum('i,ijk->jk',S,basis);dU=np.einsum('i,ijk->jk',dS,basis)
  y=T[:,None,None]*Y+G[:,None,None]*pr(U)
  dy=dT[:,None,None]*Y+T[:,None,None]*dY+dG[:,None,None]*pr(U)+G[:,None,None]*(dpr(U)+pr(dU))
  return y,dy
 y,dy=solve(R,dR);v,dv=solve(-np.sqrt(2)*R+(1+np.sqrt(2))*y,-np.sqrt(2)*dR+(1+np.sqrt(2))*dy)
 _,_,J,dJ,d,dd=boost(e,de,-b,-db)
 return congr(J,dJ,v,dv,d,dd)
def entropy(n,w):
 f=np.c_[n,n[:,0]**2-n[:,2]**2,n[:,1]**2-n[:,2]**2,n[:,0]*n[:,1],n[:,0]*n[:,2],n[:,1]*n[:,2]]
 q0=w/w.sum();Z=np.vstack([np.ones(len(n)),f.T])
 def fit(t):
  lp=linprog(np.r_[np.zeros(len(n)),-1.],A_ub=np.c_[-np.eye(len(n)),q0],b_ub=np.zeros(len(n)),A_eq=np.c_[Z,np.zeros(9)],b_eq=np.r_[1,t],bounds=[(0,None)]*len(n)+[(0,1)],method='highs')
  if not lp.success:return dict(feasible=False,lp_status=lp.status)
  margin=float(lp.x[-1]);lam=np.zeros(8)
  for k in range(100):
   u=np.log(q0)+f@lam;p=np.exp(u-logsumexp(u));mu=p@f;r=mu-t;cov=(f-mu).T@(p[:,None]*(f-mu))
   if np.linalg.norm(r)<1e-11:break
   step=np.linalg.solve(cov,r)
   for j in range(40):
    x=lam-step*2.**(-j);v=np.log(q0)+f@x;pr=np.exp(v-logsumexp(v))
    if np.linalg.norm(pr@f-t)<np.linalg.norm(r):lam=x;break
   else:break
  u=np.log(q0)+f@lam;p=np.exp(u-logsumexp(u));err=float(np.linalg.norm(p@f-t));eig=np.linalg.eigvalsh(cov)
  return dict(feasible=True,interior_margin=margin,relative_min_intensity=float(np.min(p/q0)),residual=err,hessian_condition=float(eig[-1]/eig[0]),lambda_norm=float(np.linalg.norm(lam)),converged=err<1e-9)
 rows=[]
 for a in json.loads((prev/'RESULT.json').read_text())['independent']:
  q=np.array(a['q']);t=np.r_[q,np.zeros(5)];rows.append(dict(family=a['family'],scale=a['scale'],shear=a['shear'],target='P_isotropic',q_norm=float(np.linalg.norm(q)),cov_min_eig=float(np.linalg.eigvalsh(np.eye(3)/3-outer(q,q))[0]),**fit(t)))
 for amp in [1.,4.,12.,24.]:
  lam=amp*np.array([.8,.2,-.4,.5,-.3,.1,.2,-.1]);u=np.log(q0)+f@lam;p=np.exp(u-logsumexp(u));t=p@f
  rows.append(dict(target='known_exp',amp=amp,**fit(t)))
 # continuum necessary covariance condition fails at q=.8 with isotropic P.
 rows.append(dict(target='invalid_covariance',q_norm=.8,cov_min_eig=1/3-.8**2,**fit(np.r_[.8,0.,0.,np.zeros(5)])))
 return rows
def main():
 with tempfile.TemporaryDirectory(prefix='c4p_bass_') as tmp:
  exe=Path(tmp)/'native';cmd=['cargo','build','--release','--lib','--locked','--offline'];p=sp.run(cmd,cwd=B,capture_output=True,text=True,timeout=180);(D/'BUILD.log').write_text(p.stdout+p.stderr);p.check_returncode();lib=B/'target/release/deps/libbianchi_rustcore.rlib'
  cmd2=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'native.rs'),'-o',str(exe)];sp.run(cmd2,check=True,timeout=120);raw=sp.check_output([str(exe)],text=True,timeout=60)
  meta=dict(build=cmd,compile=cmd2,native_sha=sha(D/'native.rs'),source_sha=sha(B/'src/homogeneous_sky/mod.rs'),binary_sha=sha(exe),prior_sha=sha(prev/'RESULT.json'))
 a={}
 for l in raw.splitlines():
  z=l.split(',');a.setdefault((int(z[0]),float(z[1]),int(z[2])),[]).append([float(v) for v in z[4:]])
 a={k:np.array(v) for k,v in a.items()};rows=[]
 for k in [0,1]:
  z=a[k,0.,0];n=z[:,:3];w=z[:,3];X=z[:,4:].reshape(-1,3,3);dX=(a[k,.001,0][:,4:]-a[k,-.001,0][:,4:]).reshape(-1,3,3)/.002;base=0.15*k
  for j,(tau,dt,b,db) in enumerate([(.12,.2,[base,-.3*base,0.],[.12,.03,.07]),(.6,-.15,[-.4*base,base,0.],[-.06,.09,.02])],1):
   X,dX=cell(n,w,X,dX,tau,dt,np.array(b),np.array(db));Y=a[k,0.,j][:,4:].reshape(-1,3,3);tests=[]
   for ep in [.001,.0001,.00001]:
    fd=(a[k,ep,j][:,4:]-a[k,-ep,j][:,4:]).reshape(-1,3,3)/(2*ep);tests.append(dict(eps=ep,relative=rel(fd,dX)))
   transverse=np.linalg.norm(np.einsum('nij,nj->ni',dX,n))/np.linalg.norm(dX)
   row=dict(case=k,stage=j,primal=rel(X,Y),tests=tests,transverse=float(transverse));rows.append(row);assert row['primal']<1e-12 and min(t['relative'] for t in tests)<1e-6 and transverse<1e-10,row
 flux=entropy(n,w);np.savez_compressed(D/'SCREENS.npz',**{f'{k}_{p:+g}_{j}':z for (k,p,j),z in a.items()})
 (D/'RESULT.json').write_text(json.dumps(dict(main=rows,moments=flux,meta=meta,scope='two native tilted collision cells at fixed lab quadrature, not live owner streaming; finite tensor realizability tests'),indent=2,allow_nan=False)+'\n');print(json.dumps(dict(main=rows,moments=flux),indent=2))
if __name__=='__main__':main()
