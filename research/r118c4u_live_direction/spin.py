"""Off-grid polarized spin constraints l<=4, orientation and angular support comparison."""
from pathlib import Path
import sys,textwrap,tempfile,subprocess as sp,numpy as np,json,time,hashlib
from scipy.optimize import linprog
from scipy.sparse import eye,hstack,csr_matrix
D=Path(__file__).resolve().parent;T=D.parent/'r118c4t_owner_spin';B=D.parents[1]/'_rustcore'
s=(T/'study.py').read_text();ns={'__file__':str(T/'study.py'),'__name__':'prior_owner'};exec(compile(s[:s.index('def main():')],str(T/'study.py'),'exec'),ns)
grid,dyad,analyze,cell=ns['grid'],ns['dyad'],ns['analyze'],ns['cell']
def norm(x):return float(np.linalg.norm(x))
def rel(x,y):return norm(x-y)/max(norm(y),1e-300)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def features(n,Y,pol):
 nr,na,_=pol.shape;t,p=dyad(n);N=np.repeat(n,na,axis=0);v=pol.reshape(-1,3);X=v[:,:,None]*v[:,None,:];J=X[:,[0,1,0,0,1],[0,1,1,2,2]];P=np.c_[N[:,0]**2,N[:,1]**2,N[:,0]*N[:,1],N[:,0]*N[:,2],N[:,1]*N[:,2]];tt=np.repeat(t,na,axis=0);pp=np.repeat(p,na,axis=0);q=np.sum(v*tt,axis=1)**2-np.sum(v*pp,axis=1)**2;u=2*np.sum(v*tt,axis=1)*np.sum(v*pp,axis=1);C=np.repeat(Y,na,axis=0).conj()*np.c_[np.ones(len(v)),q+1j*u,q-1j*u][:,:,None];return np.c_[np.ones(len(v)),N,P,J,C.real.reshape(len(v),-1),C.imag.reshape(len(v),-1)]
def pols(n,count,angle=0.):
 t,p=dyad(n);x=angle+np.arange(count)*np.pi/count;return np.cos(x)[None,:,None]*t[:,None,:]+np.sin(x)[None,:,None]*p[:,None,:]
def main():
 z=np.load(T/'OWNER.npz');n,w=z['n'],z['w'];nd,wd=grid(16,32);beams=np.array([[.23,.4,.887],[-.63,.31,.71],[.44,-.81,.38]]);beams/=np.linalg.norm(beams,axis=1)[:,None];angles=[.19,.37,.71];grids=[(n,w),(nd,wd)]
 for u in beams:
  v=n[np.argmax(n@u)];k=np.cross(v,u);K=np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]]);R=np.eye(3)+K+K@K/(1+v@u);grids.append((np.r_[n,n@R.T],np.r_[w/2,w/2]))
 alln=np.concatenate([g[0] for g in grids]+[beams]);src=(T/'native.rs').read_text();(D/'basis.rs').write_text(src)
 with tempfile.TemporaryDirectory(prefix='c4u_spin_') as tmp:
  f=Path(tmp)/'directions.csv';np.savetxt(f,alln,delimiter=',',fmt='%.17e');exe=Path(tmp)/'basis';lib=B/'target/release/deps/libbianchi_rustcore.rlib';sp.run(['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'basis.rs'),'-o',str(exe)],check=True,timeout=120);raw=sp.check_output([str(exe),'basis',str(f)],text=True,timeout=120);bs=sha(exe)
 Y=np.zeros((len(alln),3,25),complex)
 for l in raw.splitlines():
  v=l.split(',')
  if v[0]=='Y':Y[tuple(map(int,v[1:4]))]=complex(float(v[4]),float(v[5]))
 Yg=np.split(Y[:-3],np.cumsum([len(x[0]) for x in grids])[:-1]);F0=features(n,Yg[0],pols(n,4));prior0=np.repeat(w/w.sum()/4,4);base=prior0@F0;rows=[];arr={'beams':beams,'angles':np.array(angles)}
 for b,u in enumerate(beams):
  th=angles[b];g0=grids[b+2];n0,w0=g0;Y0=Yg[b+2];j=int(np.argmax(n0@u));assert norm(n0[j]-u)<1e-12;pb=pols(u[None,:],2,th);bf=features(u[None,:],Y[-3+b:-3+b+1] if b<2 else Y[-1:],pb)
  # Exact explicit measure for reference on beam-aligned support.
  for delta in [.02,.001]:
   for polfrac in [.9,1.]:
    target=delta*base+(1-delta)*((1+polfrac)/2*bf[0]+(1-polfrac)/2*bf[1]);Xref=delta*(np.eye(3)-n0[:,:,None]*n0[:,None,:])/2;E=(1+polfrac)/2*np.outer(pb[0,0],pb[0,0])+(1-polfrac)/2*np.outer(pb[0,1],pb[0,1]);Xref[j]+=(1-delta)*E/(w0[j]/w0.sum());Zref,_,_=cell(n0,w0,Xref,.7,0.);ref=analyze(Y0,Zref,n0,w0)
    for name,k,count in [('native4',0,4),('regular4',1,4),('rotated4',b+2,4),('rotated16',b+2,16),('rotated_adapt6',b+2,6)]:
     n1,w1=grids[k];Y1=Yg[k];pol=pols(n1,4) if name=='rotated_adapt6' else pols(n1,count)
     if name=='rotated_adapt6':
      # Add the target polarization axis projected into each screen and its orthogonal partner.
      v=pb[0,0];t=v-n1*(n1@v)[:,None];nn=np.linalg.norm(t,axis=1);bad=nn<1e-12;t[bad]=dyad(n1)[0][bad];t/=np.linalg.norm(t,axis=1)[:,None];pol=np.concatenate([pol,t[:,None,:],np.cross(n1,t)[:,None,:]],axis=1)
     count=pol.shape[1];f=features(n1,Y1,pol);prior=np.repeat(w1/w1.sum()/count,count);K=len(f);ineq=hstack([-eye(K,format='csr'),csr_matrix(prior[:,None])],format='csr');eq=np.c_[f.T,np.zeros(f.shape[1])];st=time.monotonic();fit=linprog(np.r_[np.zeros(K),-1.],A_ub=ineq,b_ub=np.zeros(K),A_eq=eq,b_eq=target,bounds=[(0,None)]*K+[(0,1)],method='highs',options={'primal_feasibility_tolerance':1e-9});row=dict(beam=b,delta=delta,polarization=polfrac,method=name,rays=len(n1),atoms=K,feasible=bool(fit.success),status=int(fit.status),seconds=time.monotonic()-st)
     if fit.success:
      weights=fit.x[:-1];X=np.einsum('na,nai,naj->nij',weights.reshape(-1,count),pol,pol)/(w1/w1.sum())[:,None,None];Z,_,_=cell(n1,w1,X,.7,0.);co=analyze(Y1,Z,n1,w1);row.update(residual=norm(weights@f-target),margin=float(fit.x[-1]),min_eig=float(np.linalg.eigvalsh(X).min()),collision_min_eig=float(np.linalg.eigvalsh(Z).min()),collision_energy_gap=abs(float(np.sum(w1*np.trace(Z,axis1=1,axis2=2))/(4*np.pi)-1)),after_harmonic_relative=rel(co,ref));assert row['residual']<1e-7 and row['min_eig']>-1e-8 and row['collision_energy_gap']<1e-10;arr[f'{b}_{delta:g}_{polfrac:g}_{name}']=weights
     rows.append(row);print(json.dumps(row),flush=True)
  arr[f'n_{b}']=n0;arr[f'w_{b}']=w0
 np.savez_compressed(D/'SPIN.npz',**arr);(D/'SPIN.json').write_text(json.dumps(dict(rows=rows,basis_sha=sha(D/'basis.rs'),binary_sha=bs,source_sha=sha(T/'study.py'),scope='three off-grid directions, spin l<=4 and tensor moments; finite LP atom orientation and angular support comparison with exact beam witness reference; source-equivalent rest collision only'),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
