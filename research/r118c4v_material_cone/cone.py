"""Multi-beam and smooth positive screens: finite atom LP vs continuous per-ray SOC."""
from pathlib import Path
import sys,json,hashlib,subprocess as sp,tempfile,time,numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from scipy.sparse import eye,hstack,csr_matrix
from cvxopt import matrix,spmatrix,solvers
D=Path(__file__).resolve().parent;U=D.parent/'r118c4u_live_direction';T=D.parent/'r118c4t_owner_spin';B=D.parents[1]/'_rustcore'
sys.path.insert(0,str(U));from spin import grid,dyad,analyze,cell,pols,features,norm,rel,sha
def rotation(v,u):
 k=np.cross(v,u);K=np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]]);return np.eye(3)+K+K@K/(1+v@u)
def Amat(n,Y):
 f=features(n,Y,pols(n,4)).reshape(len(n),4,-1)
 return np.stack([(f[:,0]+f[:,2])/2,(f[:,0]-f[:,2])/2,(f[:,1]-f[:,3])/2],axis=1).reshape(3*len(n),-1).T
def screen(n,w,z):
 t,p=dyad(n);I,Q,U=z.reshape(-1,3).T/(w/w.sum())
 return .5*(I[:,None,None]*(t[:,:,None]*t[:,None,:]+p[:,:,None]*p[:,None,:])+Q[:,None,None]*(t[:,:,None]*t[:,None,:]-p[:,:,None]*p[:,None,:])+U[:,None,None]*(t[:,:,None]*p[:,None,:]+p[:,:,None]*t[:,None,:]))
def stokes(n,w,X):
 t,p=dyad(n);I=np.trace(X,axis1=1,axis2=2);Q=np.einsum('ni,nij,nj->n',t,X,t)-np.einsum('ni,nij,nj->n',p,X,p);U=2*np.einsum('ni,nij,nj->n',t,X,p);z=np.c_[I,Q,U]*(w/w.sum())[:,None];return z.ravel()/z[:,0].sum()
def cone(A,target,w):
 nr=len(w);N=3*nr;_,R,piv=qr(A.T,mode='economic',pivoting=True);diag=abs(np.diag(R));rank=int(np.sum(diag>diag.max()*1e-11));ids=piv[:rank]
 # Check exact linear consistency before cone optimization.
 z=np.linalg.lstsq(A[ids],target[ids],rcond=None)[0];lin=norm(A@z-target)
 if lin>1e-8:return None,dict(status='linear_inconsistent',linear_residual=lin,rank=rank)
 J=list(range(N))+[N]*(nr+2);I=list(range(2,N+2))+[2+3*k for k in range(nr)]+[0,1];V=[-1.]*N+list(w/w.sum())+[-1.,1.]
 G=spmatrix(V,I,J,(N+2,N+1));h=matrix(np.r_[0.,1.,np.zeros(N)]);c=matrix(np.r_[np.zeros(N),-1.]);AA=matrix(np.c_[A[ids],np.zeros(rank)]);b=matrix(target[ids]);solvers.options.update(show_progress=False,maxiters=80,abstol=1e-9,reltol=1e-8,feastol=1e-9)
 try:r=solvers.conelp(c,G,h,{'l':2,'q':[3]*nr,'s':[]},AA,b)
 except Exception as e:return None,dict(status='exception',error=str(e),rank=rank,linear_residual=lin)
 meta=dict(status=r['status'],rank=rank,linear_residual=lin,iterations=int(r['iterations']))
 if r['x'] is None:return None,meta
 z=np.array(r['x']).ravel();x=z[:-1];X=x.reshape(nr,3);meta.update(margin=float(z[-1]),residual=norm(A@x-target),cone_min=float(np.min(X[:,0]-np.hypot(X[:,1],X[:,2]))))
 if r['status']!='optimal' or meta['residual']>1e-7 or meta['cone_min']<-1e-9:return None,meta
 return x,meta
def lp(n,w,Y,target,pol):
 f=features(n,Y,pol);nr,na,_=pol.shape;prior=np.repeat(w/w.sum()/na,na);K=len(f);ineq=hstack([-eye(K,format='csr'),csr_matrix(prior[:,None])],format='csr');eq=np.c_[f.T,np.zeros(f.shape[1])]
 fit=linprog(np.r_[np.zeros(K),-1.],A_ub=ineq,b_ub=np.zeros(K),A_eq=eq,b_eq=target,bounds=[(0,None)]*K+[(0,1)],method='highs',options={'primal_feasibility_tolerance':1e-9})
 if not fit.success:return None,dict(status=str(fit.status),atoms=K)
 wt=fit.x[:-1];X=np.einsum('na,nai,naj->nij',wt.reshape(-1,na),pol,pol)/(w/w.sum())[:,None,None];return stokes(n,w,X),dict(status='optimal',atoms=K,margin=float(fit.x[-1]),residual=norm(wt@f-target))
def main():
 z=np.load(T/'OWNER.npz');n,w=z['n'],z['w'];nd,wd=grid(16,32);u=np.array([[.23,.4,.887],[-.63,.31,.71]]);u/=np.linalg.norm(u,axis=1)[:,None];angles=[.19,.37];R=[rotation(n[np.argmax(n@x)],x) for x in u];nu=np.concatenate([n,n@R[0].T,n@R[1].T]);wu=np.tile(w/3,3);grids=[(n,w),(nu,wu),(nd,wd)];alln=np.concatenate([g[0] for g in grids])
 with tempfile.TemporaryDirectory(prefix='c4v_cone_') as tmp:
  exe=Path(tmp)/'basis';f=Path(tmp)/'directions.csv';np.savetxt(f,alln,delimiter=',',fmt='%.17e');lib=B/'target/release/deps/libbianchi_rustcore.rlib';sp.run(['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(U/'basis.rs'),'-o',str(exe)],check=True,timeout=120);raw=sp.check_output([str(exe),'basis',str(f)],text=True,timeout=120);bs=sha(exe)
 Y=np.zeros((len(alln),3,25),complex)
 for l in raw.splitlines():
  v=l.split(',')
  if v[0]=='Y':Y[tuple(map(int,v[1:4]))]=complex(float(v[4]),float(v[5]))
 Ys=np.split(Y,np.cumsum([len(x[0]) for x in grids])[:-1]);As=[Amat(n,Y) for (n,w),Y in zip(grids,Ys)]
 beamvec=[pols(x[None,:],2,a)[0,0] for x,a in zip(u,angles)];rows=[];arr={'directions':u,'angles':np.array(angles)}
 for label,delta,kref in [('two_beam_002',.02,1),('two_beam_0001',.001,1),('smooth',None,2)]:
  nn,ww=grids[kref];Yref=Ys[kref];Pj=np.eye(3)-nn[:,:,None]*nn[:,None,:]
  if delta is None:
   M=np.array([[1.6,.18,.12],[.18,.75,.09],[.12,.09,.95]]);X=(Pj@M@Pj)*(1+.25*(nn@u[0])+.35*(nn@u[1])**2)[:,None,None]
  else:
   X=delta*.5*Pj
   for j,(v,q) in enumerate(zip(beamvec,u)):
    k=int(np.argmax(nn@q));assert norm(nn[k]-q)<1e-12;X[k]+=(1-delta)*([.61,.39][j])*np.outer(v,v)/(ww[k]/ww.sum())
  z=stokes(nn,ww,X);X=screen(nn,ww,z);target=As[kref]@z;Z,_,_=cell(nn,ww,X,.7,0.);ref=analyze(Yref,Z,nn,ww);arr[label+'_target']=target;arr[label+'_reference']=ref
  for k,((n0,w0),Y0,A) in enumerate(zip(grids,Ys,As)):
   for method in ['fixed4','adaptive8','continuous']:
    st=time.monotonic()
    if method=='continuous':z,meta=cone(A,target,w0)
    else:
     pol=pols(n0,4)
     if method=='adaptive8':
      extra=[]
      for v in beamvec:
       q=v-n0*(n0@v)[:,None];qn=np.linalg.norm(q,axis=1);bad=qn<1e-12;q[bad]=dyad(n0)[0][bad];q/=np.linalg.norm(q,axis=1)[:,None];extra.extend([q[:,None,:],np.cross(n0,q)[:,None,:]])
      pol=np.concatenate([pol,*extra],axis=1)
     z,meta=lp(n0,w0,Y0,target,pol)
    row=dict(case=label,grid=k,rays=len(n0),method=method,seconds=time.monotonic()-st,feasible=z is not None,**meta)
    if z is not None:
     X=screen(n0,w0,z);Z,_,_=cell(n0,w0,X,.7,0.);co=analyze(Y0,Z,n0,w0);energy=float(np.sum(w0*np.trace(Z,axis1=1,axis2=2))/w0.sum());row.update(full_residual=norm(A@z-target),min_eig=float(np.linalg.eigvalsh(X).min()),energy_gap=abs(energy-1),harmonic_gap=rel(co,ref));assert row['full_residual']<1e-7 and row['min_eig']>-1e-7 and row['energy_gap']<1e-10
     arr[f'{label}_{k}_{method}']=z
    rows.append(row);print(json.dumps(row),flush=True)
 for k,((n,w),A) in enumerate(zip(grids,As)):arr[f'A_{k}']=A;arr[f'n_{k}']=n;arr[f'w_{k}']=w
 np.savez_compressed(D/'CONE.npz',**arr);(D/'CONE.json').write_text(json.dumps(dict(rows=rows,binary_sha=bs,basis_sha=sha(U/'basis.rs'),scope='three actual native l<=4 spin tensor moment targets on finite angular support, continuous per-ray PSD cone vs finite orientations. Positive witness and source-equivalent Thomson collision; no universal continuum quadrature optimality.'),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
