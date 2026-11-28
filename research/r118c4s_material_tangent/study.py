"""Actual material-table local explicit forcing derivative with stable Thomson increment."""
from pathlib import Path
import numpy as np,subprocess as sp,tempfile,json,hashlib,sys
from scipy.optimize import linprog
from scipy.linalg import null_space
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore';PRIOR=D.parent/'r118c4n_rei_stage_owner'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
pair=[(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)];basis=np.zeros((6,3,3))
for k,(i,j) in enumerate(pair):basis[k,i,j]=basis[k,j,i]=1
def pack(x):return np.array([x[i,j] for i,j in pair])
def unpack(x):return np.einsum('i,ijk->jk',x,basis)
def stf(x):return x-np.eye(3)*np.trace(x)/3
def cell(n,w,X,tau,dtau):
 Pj=np.eye(3)-n[:,:,None]*n[:,None,:];g=1-1/np.sqrt(2);s=g*tau;ds=g*dtau
 avg=lambda y:np.einsum('i,ijk->jk',w,y);project=lambda U:Pj@U@Pj
 K=lambda y:3/(8*np.pi)*project(avg(y))
 L=lambda y:K(y)-y
 a=s/(1+s);S=np.eye(6)-a*3/(8*np.pi)*np.stack([pack(avg(project(U))) for U in basis],axis=1)
 def inv(y):return (y+a*3/(8*np.pi)*project(unpack(np.linalg.solve(S,pack(avg(y))))))/(1+s)
 # Exact resolvent increment: avoid subtracting two O(1) stage states.
 k1=inv(L(X));d1=s*k1;dk1=inv(ds*L(k1));dd1=ds*k1+s*dk1
 Z=X+(1+np.sqrt(2))*d1;dZ=(1+np.sqrt(2))*dd1;k2=inv(L(Z));dk2=inv(L(dZ)+ds*L(k2));delta=(1+np.sqrt(2))*d1+s*k2;ddelta=dZ+ds*k2+s*dk2
 return X+delta,ddelta,delta
def grids(n,w):
 u=np.array([.23,.4,.887]);u/=np.linalg.norm(u);v=n[np.argmax(n@u)];c=v@u;k=np.cross(v,u);K=np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]]);R=np.eye(3)+K+K@K/(1+c)
 return u,[(n,w),(np.r_[n,n@R.T],np.r_[w/2,w/2])]
def features(n,e):
 P=n[:,:,None]*n[:,None,:];J=e[:,:,None]*e[:,None,:];return np.c_[np.ones(len(n)),n,P[:,0,0],P[:,1,1],P[:,0,1],P[:,0,2],P[:,1,2],J[:,0,0],J[:,1,1],J[:,0,1],J[:,0,2],J[:,1,2]]
def polar(n,w):
 u,gs=grids(n,w);v=np.cross(u,[0,1,0]);v/=np.linalg.norm(v);rows=[];arrays={}
 for k,(n,w) in enumerate(gs):
  # Four rank-one polarization orientations per ray; equal prior is isotropic screen.
  ref=np.zeros_like(n);ref[:,2]=1;bad=abs(n[:,2])>.9;ref[bad]=[1,0,0];t=np.cross(n,ref);t/=np.linalg.norm(t,axis=1)[:,None];p=np.cross(n,t)
  E=np.stack([t,p,(t+p)/np.sqrt(2),(t-p)/np.sqrt(2)],axis=1);F=features(np.repeat(n,4,axis=0),E.reshape(-1,3));prior=np.repeat(w/w.sum()/4,4);base=prior@F
  # Beam polarization aligned to one actual augmented ray's local basis to provide a known strict witness.
  if k==1:
   j=int(np.argmax(n@u));vb=t[j];assert np.linalg.norm(n[j]-u)<1e-12
  else:
   nn,ww=gs[1];j=int(np.argmax(nn@u));rb=np.array([1,0,0]) if abs(u[2])>.9 else np.array([0,0,1]);vb=np.cross(u,rb);vb/=np.linalg.norm(vb)
  beam=features(u[None,:],vb[None,:])[0];beam2=features(u[None,:],np.cross(u,vb)[None,:])[0]
  for delta in [.1,.01,.001]:
   for pol in [0.,.9,1.]:
    target=delta*base+(1-delta)*((1+pol)/2*beam+(1-pol)/2*beam2)
    K=len(F);A=np.c_[-np.eye(K),prior];eq=np.c_[F.T,np.zeros(len(target))]
    fit=linprog(np.r_[np.zeros(K),-1.],A_ub=A,b_ub=np.zeros(K),A_eq=eq,b_eq=target,bounds=[(0,None)]*K+[(0,1)],method='highs')
    row=dict(grid=k,rays=len(n),delta=delta,polarization=pol,feasible=bool(fit.success),status=int(fit.status))
    if fit.success:
     weights=fit.x[:-1];X=np.einsum('na,nai,naj->nij',weights.reshape(-1,4),E,E)/(w/w.sum())[:,None,None];J=np.einsum('i,ijk->jk',w/w.sum(),X);P=np.einsum('i,ij,ik->jk',np.trace(X,axis1=1,axis2=2)*w/w.sum(),n,n);r=np.linalg.norm(weights@F-target)
     # Actual source-owned algebraic SDIRK closure, independent of native private Photon ctor.
     Y,_,_=cell(n,w,X,0.7,0.);energy=float(np.sum(w*np.trace(Y,axis1=1,axis2=2)));e0=float(np.sum(w*np.trace(X,axis1=1,axis2=2)))
     row.update(residual=float(r),margin=float(fit.x[-1]),min_screen_eig=float(np.linalg.eigvalsh(X).min()),bound_eig=float(np.linalg.eigvalsh(np.eye(3)-P-J).min()),collision_min_eig=float(np.linalg.eigvalsh(Y).min()),collision_energy_gap=abs(energy/e0-1),collision_transverse=float(np.linalg.norm(np.einsum('nij,nj->ni',Y,n))/np.linalg.norm(Y)))
     assert r<1e-8 and row['min_screen_eig']>-1e-9 and row['bound_eig']>-1e-9 and row['collision_energy_gap']<1e-10
     arrays[f'{k}_{delta:g}_{pol:g}']=X;arrays[f'{k}_{delta:g}_{pol:g}_after']=Y
    rows.append(row)
  arrays[f'n_{k}']=n;arrays[f'w_{k}']=w
 return rows,arrays
def main():
 with tempfile.TemporaryDirectory(prefix='c4s_bass_') as tmp:
  cmd=['cargo','build','--release','--lib','--locked','--offline'];r=sp.run(cmd,cwd=B,capture_output=True,text=True,timeout=180);(D/'BUILD.log').write_text(r.stdout+r.stderr);r.check_returncode()
  exe=Path(tmp)/'native';lib=B/'target/release/deps/libbianchi_rustcore.rlib';cmd2=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'native.rs'),'-o',str(exe)];sp.run(cmd2,check=True,timeout=120);args=[str(PRIOR/(x+'_stage.csv')) for x in ['base','H+0.01','H-0.01']];raw=sp.check_output([str(exe),*args],text=True,timeout=120);meta=dict(native_sha=sha(D/'native.rs'),source_sha=sha(B/'src/kinetic/owned_thomson.rs'),binary_sha=sha(exe),tables={Path(x).name:sha(Path(x)) for x in args})
 stage={};amp={};geom={};rays={}
 for l in raw.splitlines():
  z=l.split(',');k,j=int(z[1]),int(z[2])
  if z[0]=='stage':stage[k,j]=np.array(list(map(float,z[3:])))
  elif z[0]=='amp':amp[k,j]=float(z[3])
  elif z[0]=='geom':geom[k,j,float(z[3])]=np.array(list(map(float,z[5:])))
  else:rays.setdefault((k,j,float(z[3]),z[4]),[]).append(list(map(float,z[6:])))
 rays={k:np.array(v) for k,v in rays.items()};rows=[];arrays={}
 for (k,j),a in stage.items():
  dt,H,rho,ne,dne=a[:5];s=a[5:14].reshape(3,3);P=a[14:23].reshape(3,3);dr=a[23];p=a[24:30];dP=np.array([[p[0],p[3],p[4]],[p[3],p[1],p[5]],[p[4],p[5],p[2]]]);dq=(dr+np.trace(dP))/(2*H*H);dS=dt*(dq*s+3*stf(dP)/(H*H));dlog=-dt*dq
  g=np.r_[dlog,dS.ravel()];tests=[]
  for ep in [.01,.001,.0001]:
   fd=(geom[k,j,ep]-geom[k,j,-ep])/(2*ep*amp[k,j]);tests.append(dict(eps=ep,relative=rel(fd,g),H_relative=rel(fd[:1],g[:1]),shear_relative=rel(fd[1:],g[1:])))
  z=rays[k,j,0.,'input'];n=z[:,:3];w=z[:,3];X=z[:,4:].reshape(-1,3,3);tau=299792458.*6.6524587051e-29/(2.1842852410855023e-18*H)*ne*dt;dta=tau*dne/ne
  Y,dY,delt=cell(n,w,X,tau,dta);C,J,_=cell(n,w,X,.2,.1);native=rays[k,j,0.,'control'][:,4:].reshape(-1,3,3)
  check=[]
  for ep in [.001,.0001]:
   fd=(rays[k,j,ep,'control'][:,4:]-rays[k,j,-ep,'control'][:,4:]).reshape(-1,3,3)/(2*ep);check.append(dict(eps=ep,relative=rel(fd,J)))
  # actual stable tangent energy trace, cancellation-free compared with input anisotropy.
  row=dict(step=k,stage=j,actual_logH=float(dlog),actual_shear_norm=float(np.linalg.norm(dS)),tau=float(tau),dtau=float(dta),collision_tangent_norm=float(np.linalg.norm(dY)),control_primal=rel(C,native),control_tests=check,geometry_tests=tests,forcing_amplification=amp[k,j])
  rows.append(row);arrays[f'{k}_{j}_stage']=a;arrays[f'{k}_{j}_geometry_jvp']=g;arrays[f'{k}_{j}_depth_jvp']=dY;arrays[f'{k}_{j}_input']=z;print(json.dumps(row),flush=True)
 p,pa=polar(n,w);np.savez_compressed(D/'STAGES.npz',**arrays,**{f'geom_{k}_{j}_{ep:g}':v for (k,j,ep),v in geom.items()},**{f'ray_{k}_{j}_{ep:g}_{t}':v for (k,j,ep,t),v in rays.items()})
 np.savez_compressed(D/'POLAR.npz',**pa)
 (D/'RESULT.json').write_text(json.dumps(dict(stages=rows,polar=p,meta=meta,scope='local explicit table forcing at actual old/mid native stages, independent amplified native geometry check, stable fixed-input rest collision depth tangent; polarized rank-one LP and source-equivalent collision; not full live owner'),indent=2,allow_nan=False)+'\n')
 print(json.dumps(p,indent=2))
if __name__=='__main__':main()
