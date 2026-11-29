"""Dual-priced ray support using source native l<=4 moment map and positive quadrature."""
from pathlib import Path
import sys,json,time,hashlib
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import qr
from scipy.sparse import eye,hstack,csr_matrix
D=Path(__file__).resolve().parent;V=D.parent/'r118c4v_material_cone'
sys.path.insert(0,str(V));from cone import cone,screen,stokes,dyad,cell
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(x):return float(np.linalg.norm(x))
def rel(x,y):return norm(x-y)/max(norm(y),1e-300)
def constraints(A,n):
 # Enforce radiation moments of every gain screen P J P as linear constraints on ray quadrature.
 t,p=dyad(n);pr=np.eye(3)-n[:,:,None]*n[:,None,:];nr=len(n);B=A.reshape(A.shape[0],nr,3)
 f=[np.ones(nr)]
 for i,j in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]:
  J=np.zeros((3,3));J[i,j]=J[j,i]=1.;X=pr@J@pr;I=np.trace(X,axis1=1,axis2=2);Q=np.einsum('ni,nij,nj->n',t,X,t)-np.einsum('ni,nij,nj->n',p,X,p);U=2*np.einsum('ni,nij,nj->n',t,X,p);f.extend(np.einsum('mri,ri->mr',B,np.c_[I,Q,U]))
 return np.array(f)
def weights(Q,target,prior):
 _,R,piv=qr(Q.T,mode='economic',pivoting=True);rank=int(np.sum(abs(np.diag(R))>abs(R[0,0])*1e-11));ids=piv[:rank];nr=len(prior);pr=prior/prior.sum()
 r=linprog(np.r_[np.zeros(nr),-1.],A_eq=np.c_[Q[ids],np.zeros(rank)],b_eq=target[ids],A_ub=hstack([-eye(nr),csr_matrix(pr[:,None])],format='csr'),b_ub=np.zeros(nr),bounds=[(0,None)]*nr+[(0,1)],method='highs',options={'primal_feasibility_tolerance':1e-9})
 if not r.success:return None,dict(status=int(r.status),rank=rank)
 w=r.x[:-1];res=norm(Q@w-target);meta=dict(status=0,rank=rank,margin=float(r.x[-1]),residual=res,min=float(w.min()))
 if res>1e-7 or w.min()<=0:return None,meta
 return w*4*np.pi,meta
def main():
 a=np.load(V/'CONE.npz');A=a['A_1'];n=a['n_1'];w=a['w_1'];nr=len(n);B=A.reshape(A.shape[0],nr,3);Q=constraints(A,n);qw=Q@(w/w.sum());rows=[];out={}
 for label in ['two_beam_002','two_beam_0001','smooth']:
  target=a[label+'_target'];atoms=[];sel=set(range(128));trace=[];st=time.monotonic()
  for j in range(128):
   for th in [0.,np.pi/2,np.pi,3*np.pi/2]:atoms.append((j,th))
  def col(j,th):return B[:,j]@np.array([1.,np.cos(th),np.sin(th)])
  F=np.stack([col(j,th) for j,th in atoms],axis=1);best=None
  for it in range(100):
   m=len(target);K=F.shape[1];E=hstack([csr_matrix(F),eye(m),-eye(m)],format='csr');r=linprog(np.r_[np.zeros(K),np.ones(2*m)],A_eq=E,b_eq=target,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9});assert r.success
   y=r.eqlin.marginals;v=np.einsum('m,mri->ri',y,B);score=v[:,0]+np.hypot(v[:,1],v[:,2]);angle=np.arctan2(v[:,2],v[:,1]);row=dict(iteration=it,atoms=K,rays=len(sel),residual=float(r.fun),max_price=float(score.max()))
   # The cone feasibility step is separate from relaxed LP: continuous orientations on the selected support.
   if it==0 or it%4==0 or r.fun<1e-8:
    ids=np.array(sorted(sel));AA=B[:,ids,:].reshape(len(target),-1);ww,wm=weights(Q[:,ids],qw,w[ids]);row['quadrature']=wm
    if ww is not None:
     z,meta=cone(AA,target,ww);row['cone']=meta
     if z is not None:best=(ids,ww,z,AA,meta);trace.append(row);break
   trace.append(row);new=[]
   for j in np.argsort(-score):
    if score[j]<1e-10:break
    th=float(angle[j])
    if any(k==j and abs(np.exp(1j*t)-np.exp(1j*th))<1e-6 for k,t in atoms):continue
    new.append((int(j),th));sel.add(int(j))
    if len(new)>=8:break
   if not new:break
   atoms.extend(new);F=np.c_[F,*[col(j,t)[:,None] for j,t in new]]
  row=dict(case=label,iterations=len(trace),status='success' if best else 'unresolved',seconds=time.monotonic()-st,trace=trace,selected_rays=len(sel))
  if best:
   ids,ww,z,AA,meta=best;nn=n[ids];X=screen(nn,ww,z);Z,_,_=cell(nn,ww,X,.7,0.);zz=stokes(nn,ww,Z);after=AA@zz;fullz=a[label+'_1_continuous'];fullX=screen(n,w,fullz);fullZ,_,_=cell(n,w,fullX,.7,0.);fullafter=A@stokes(n,w,fullZ)
   # stokes() normalizes energy, so record physical energy independently.
   energy=lambda X,w:float(np.sum(w*np.trace(X,axis1=1,axis2=2))/w.sum())
   timing=[]
   for ni,wi,xi in [(nn,ww,X),(n,w,fullX)]:
    st0=time.monotonic()
    for _ in range(6):cell(ni,wi,xi,.7,0.)
    timing.append((time.monotonic()-st0)/6)
   row.update(rays=len(ids),moment_residual=norm(AA@z-target),collision_moment_gap=rel(after,fullafter),energy_gap=abs(energy(Z,ww)-energy(X,ww)),cone_margin=meta['margin'],quadrature_residual=norm(Q[:,ids]@(ww/ww.sum())-qw),collision_seconds=timing,ray_fraction=len(ids)/nr)
   assert row['moment_residual']<1e-7 and row['energy_gap']<1e-10
   out[label+'_ids']=ids;out[label+'_weights']=ww;out[label+'_stokes']=z;out[label+'_after']=after;out[label+'_full_after']=fullafter
  rows.append(row);print(json.dumps({k:v for k,v in row.items() if k!='trace'}),flush=True)
 np.savez_compressed(D/'DUAL.npz',**out);(D/'DUAL.json').write_text(json.dumps(dict(rows=rows,source_sha=sha(V/'CONE.npz'),scope='finite candidate pool (384 native plus two rotated supports already contains beam directions); dual-priced continuous screen orientation, selected angular support positive gain-moment quadrature, no continuum optimality'),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
