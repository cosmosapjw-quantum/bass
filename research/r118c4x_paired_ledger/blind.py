"""Blind dual pricing and angular refinement; the exact beam directions are never inserted."""
from pathlib import Path
import sys,json,time,hashlib,subprocess as sp,tempfile
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import eye,hstack,csr_matrix
D=Path(__file__).resolve().parent;W=D.parent/'r118c4w_advance_dual';V=D.parent/'r118c4v_material_cone';U=D.parent/'r118c4u_live_direction';B=D.parents[1]/'_rustcore'
sys.path.insert(0,str(W));from dual import constraints,weights,cone,screen,stokes,dyad,cell,rel,norm,sha
sys.path.insert(0,str(V));from cone import Amat
def fibonacci(N):
 z=1-2*(np.arange(N)+.5)/N;phi=np.arange(N)*np.pi*(3-np.sqrt(5));return np.c_[np.sqrt(1-z*z)*np.cos(phi),np.sqrt(1-z*z)*np.sin(phi),z]
def basis(n,exe,tmp):
 f=Path(tmp)/'directions.csv';np.savetxt(f,n,delimiter=',',fmt='%.17e');raw=sp.check_output([str(exe),'basis',str(f)],text=True,timeout=120);Y=np.zeros((len(n),3,25),complex)
 for l in raw.splitlines():
  v=l.split(',')
  if v[0]=='Y':Y[tuple(map(int,v[1:4]))]=complex(float(v[4]),float(v[5]))
 return Amat(n,Y).reshape(-1,len(n),3)
def main():
 a=np.load(V/'CONE.npz');A0=a['A_0'];n0=a['n_0'];w0=a['w_0'];Q0=constraints(A0,n0);q0=Q0@(w0/w0.sum());rows=[];arr={};st=time.monotonic()
 with tempfile.TemporaryDirectory(prefix='c4x_blind_') as tmp:
  exe=Path(tmp)/'basis';lib=B/'target/release/deps/libbianchi_rustcore.rlib';sp.run(['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(U/'basis.rs'),'-o',str(exe)],check=True,timeout=120);binary_sha=sha(exe)
  npre=np.r_[n0,fibonacci(1024)];Bpre=np.concatenate([A0.reshape(-1,len(n0),3),basis(npre[len(n0):],exe,tmp)],axis=1)
  for label in ['two_beam_002','two_beam_0001','smooth']:
   n=npre.copy();BB=Bpre.copy();target=a[label+'_target'];m=len(target);atoms=[];sel=set(range(len(n0)));trace=[];best=None;t0=time.monotonic()
   for j in range(len(n0)):
    for th in [0.,np.pi/2,np.pi,3*np.pi/2]:atoms.append((j,th))
   def col(j,th):return BB[:,j]@np.array([1.,np.cos(th),np.sin(th)])
   F=np.stack([col(j,th) for j,th in atoms],axis=1)
   for it in range(80):
    K=F.shape[1];E=hstack([csr_matrix(F),eye(m),-eye(m)],format='csr');r=linprog(np.r_[np.zeros(K),np.ones(2*m)],A_eq=E,b_eq=target,bounds=(0,None),method='highs',options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    if not r.success:trace.append(dict(iteration=it,status=int(r.status)));break
    y=r.eqlin.marginals;v=np.einsum('m,mri->ri',y,BB);score=v[:,0]+np.hypot(v[:,1],v[:,2]);angle=np.arctan2(v[:,2],v[:,1]);row=dict(iteration=it,atoms=K,rays=len(sel),pool=len(n),residual=float(r.fun),max_price=float(score.max()))
    if it==0 or it%4==0 or r.fun<1e-8:
     ids=np.array(sorted(sel));A=BB[:,ids,:].reshape(m,-1);Q=constraints(A,n[ids]);prior=np.ones(len(ids));prior[:len(n0)]=w0/w0.mean();ww,wm=weights(Q,q0,prior);row['quadrature']=wm
     if ww is not None:
      z,meta=cone(A,target,ww);row['cone']=meta
      if z is not None:best=(ids,ww,z,A,meta);trace.append(row);break
    trace.append(row)
    # Local spherical stencil about the largest-price points. Radius schedule is independent of beam directions.
    centers=[];radius=max(.0003,.08*.72**(it//4))
    for j in np.argsort(-score):
     if any(n[j]@n[k]>np.cos(max(radius,.008)) for k in centers):continue
     centers.append(int(j))
     if len(centers)==6:break
    nc=n[centers];t,p=dyad(nc);angles=np.arange(8)*np.pi/4;nn=(np.cos(radius)*nc[:,None,:]+np.sin(radius)*(np.cos(angles)[None,:,None]*t[:,None,:]+np.sin(angles)[None,:,None]*p[:,None,:])).reshape(-1,3);nn/=np.linalg.norm(nn,axis=1)[:,None]
    # No duplicate directions are added.
    mask=np.max(nn@n.T,axis=1)<1-1e-14;nn=nn[mask]
    if len(nn):
     bnew=basis(nn,exe,tmp);n=np.r_[n,nn];BB=np.concatenate([BB,bnew],axis=1);v=np.einsum('m,mri->ri',y,BB);score=v[:,0]+np.hypot(v[:,1],v[:,2]);angle=np.arctan2(v[:,2],v[:,1])
    new=[]
    for j in np.argsort(-score):
     if score[j]<1e-10:break
     th=float(angle[j])
     if any(k==j and abs(np.exp(1j*t)-np.exp(1j*th))<1e-6 for k,t in atoms):continue
     new.append((int(j),th));sel.add(int(j))
     if len(new)>=10:break
    if not new:break
    atoms.extend(new);F=np.c_[F,*[col(j,t)[:,None] for j,t in new]]
    if it%8==0:print(label,it,len(sel),r.fun,flush=True)
   row=dict(case=label,status='success' if best else 'unresolved',iterations=len(trace),pool=len(n),selected_rays=len(sel),seconds=time.monotonic()-t0,trace=trace)
   if best:
    ids,w,z,A,meta=best;nn=n[ids];X=screen(nn,w,z);Z,_,_=cell(nn,w,X,.7,0.);af=A@stokes(nn,w,Z);nref=a['n_1'];wref=a['w_1'];Zr,_,_=cell(nref,wref,screen(nref,wref,a[label+'_1_continuous']),.7,0.);rf=a['A_1']@stokes(nref,wref,Zr)
    energy=float(np.sum(w*np.trace(Z,axis1=1,axis2=2))/w.sum())
    # Beam positions are used only for this post-hoc distance diagnostic.
    beams=a['directions'];dist=np.arccos(np.clip(np.max(nn@beams.T,axis=0),-1,1))
    row.update(rays=len(ids),moment_residual=norm(A@z-target),collision_relative=rel(af,rf),energy_gap=abs(energy-1),quadrature_residual=norm(constraints(A,nn)@(w/w.sum())-q0),min_beam_distance_rad=dist.tolist(),margin=meta['margin'])
    assert row['moment_residual']<1e-7 and row['energy_gap']<1e-10 and np.min(dist)>1e-10
    arr[label+'_n']=nn;arr[label+'_w']=w;arr[label+'_z']=z;arr[label+'_A']=A;arr[label+'_after']=af;arr[label+'_reference']=rf
   rows.append(row);print(json.dumps({k:v for k,v in row.items() if k!='trace'}),flush=True)
 np.savez_compressed(D/'BLIND.npz',**arr);(D/'BLIND.json').write_text(json.dumps(dict(rows=rows,source_sha=sha(V/'CONE.npz'),basis_sha=sha(U/'basis.rs'),binary_sha=binary_sha,seconds=time.monotonic()-st,scope='blind support search from native128 plus independent Fibonacci1024 and dual local refinements; beam positions never used until posthoc distance diagnostic; finite candidate and numerical cone feasibility only'),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
