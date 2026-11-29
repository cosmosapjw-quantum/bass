"""Blind flat-moment recovery on native l<=4 scalar harmonics, then independent PSD feasibility."""
from pathlib import Path
import sys,json,time,subprocess as sp,tempfile
import numpy as np
from scipy.linalg import eigh
D=Path(__file__).resolve().parent;X=D.parent/'r118c4x_paired_ledger';V=D.parent/'r118c4v_material_cone';U=D.parent/'r118c4u_live_direction';B=D.parents[1]/'_rustcore'
sys.path.insert(0,str(X));from blind import basis,weights,constraints,cone,screen,stokes,cell,norm,rel,sha
from cone import rotation
def b2(n):
 x,y,z=n.T;return np.c_[np.ones(len(n)),x,y,z,x*x,y*y,x*y,x*z,y*z]
def moments(n,A,w):
 ids=np.r_[0:9,14:39,89:114];M=A[ids,0::3].T;b=b2(n);p=np.einsum('ni,nj->nij',b,b).reshape(len(n),-1)
 q=np.einsum('ni,nj,nk->nijk',b[:,:4],b[:,:4],n).reshape(len(n),-1)
 coeff=np.linalg.lstsq(M,np.c_[p,q],rcond=1e-12)[0]
 assert np.max(abs(M@coeff-np.c_[p,q]))<1e-11
 iso=(w/w.sum())@np.c_[p,q]
 return ids,coeff,iso
def recover(t,ids,coeff,iso):
 v=t[ids]@coeff/t[0];M=v[:81].reshape(9,9);I=iso[:81].reshape(9,9);M=(M+M.T)/2
 ev=eigh(M,I,eigvals_only=True);delta=float(ev[0]);r=dict(delta=delta,gen_eigs=ev.tolist())
 if delta< -1e-10 or delta>=1-1e-10:return None, r|dict(status='invalid mixture')
 v=(v-delta*iso)/(1-delta);M=v[:81].reshape(9,9);M=(M+M.T)/2;M1=M[:4,:4]
 e2=np.linalg.eigvalsh(M);e,Q=np.linalg.eigh(M1);r2=int(np.sum(e2>1e-9));r1=int(np.sum(e>1e-9));r.update(rank1=r1,rank2=r2)
 if r1!=r2 or not 1<=r1<=4 or e2[0]<-1e-9:return None,r|dict(status='rank rejected')
 W=Q[:,-r1:]/np.sqrt(e[-r1:]);T=v[81:].reshape(4,4,3);T=np.stack([W.T@T[:,:,k]@W for k in range(3)])
 T=(T+T.transpose(0,2,1))/2
 comm=max(norm(A@C-C@A) for A in T for C in T)
 _,O=np.linalg.eigh(T[0]+np.sqrt(2)*T[1]+np.sqrt(3)*T[2]);n=np.stack([np.diag(O.T@A@O) for A in T],axis=1);unit=float(np.max(abs(np.linalg.norm(n,axis=1)-1)))
 w=np.linalg.lstsq(b2(n)[:,:4].T,M1[0],rcond=None)[0];rec=b2(n).T@(w[:,None]*b2(n));err=norm(rec-M)
 r.update(commutator=comm,unit=unit,moment_error=err,weights=w.tolist())
 if max(comm,unit,err)>1e-8 or w.min()<-1e-10:return None,r|dict(status='flat extension rejected')
 return n,r|dict(status='recovered')
def main():
 a=np.load(V/'CONE.npz');A0=a['A_0'];n0=a['n_0'];w0=a['w_0'];Q0=constraints(A0,n0);q0=Q0@(w0/w0.sum());ids,C,iso=moments(n0,A0,w0)
 beams=np.array([[.23,.4,.887],[-.63,.31,.71],[.44,-.81,.38],[-.7,-.42,-.58],[.1,.82,-.56]]);beams/=np.linalg.norm(beams,axis=1)[:,None];cop=np.c_[np.cos(np.arange(4)*1.4),np.sin(np.arange(4)*1.4),np.zeros(4)]
 rows=[];out={};start=time.monotonic()
 with tempfile.TemporaryDirectory(prefix='c4y_multi_') as tmp:
  exe=Path(tmp)/'basis';lib=B/'target/release/deps/libbianchi_rustcore.rlib';sp.run(['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(U/'basis.rs'),'-o',str(exe)],check=True,timeout=120);bs=sha(exe)
  cases=[(f'{r}beam_{de:g}',beams[:r],de) for r in [3,4] for de in [.02,.001]]+[('five_beam',beams,.02),('coplanar',cop,.02),('smooth',None,None)]
  for k,truth,delta in cases:
   t0=time.monotonic()
   if truth is None:target=a['smooth_target']
   else:
    nr=np.concatenate([n0]+[n0@rotation(n0[np.argmax(n0@x)],x).T for x in truth]);wr=np.tile(w0/(len(truth)+1),len(truth)+1);Ar=basis(nr,exe,tmp).reshape(A0.shape[0],-1)
    zr=np.zeros((len(nr),3));zr[:,0]=delta*wr/wr.sum();ww=np.arange(1,len(truth)+1,dtype=float);ww/=ww.sum()
    for j,x in enumerate(truth):
     ix=int(np.argmax(nr@x));assert norm(nr[ix]-x)<1e-12
     I=(1-delta)*ww[j];zr[ix]+=I*np.array([1.,.91*np.cos(2*(.19+j*.31)),.91*np.sin(2*(.19+j*.31))])
    target=Ar@zr.ravel()
   n,meta=recover(target,ids,C,iso);row=dict(case=k,**meta)
   if n is not None:
    n1=np.r_[n0,n];A=np.concatenate([A0.reshape(-1,len(n0),3),basis(n,exe,tmp)],axis=1).reshape(A0.shape[0],-1);w,wm=weights(constraints(A,n1),q0,np.r_[w0/w0.mean(),np.ones(len(n))]);row['quadrature']=wm
    if w is not None:
     z,cm=cone(A,target,w);row['cone']=cm
     if z is not None:
      Z,_,_=cell(n1,w,screen(n1,w,z),.7,0.);af=A@stokes(n1,w,Z);Zr,_,_=cell(nr,wr,screen(nr,wr,zr.ravel()),.7,0.);rf=Ar@stokes(nr,wr,Zr)
      row.update(feasible=True,rays=len(n1),reference_rays=len(nr),reference_direction_error=float(np.max(np.min(np.linalg.norm(n[:,None]-truth[None,:],axis=-1),axis=1))),moment_residual=norm(A@z-target),collision_relative=rel(af,rf),energy_gap=abs(float(np.sum(w*np.trace(Z,axis1=1,axis2=2))/w.sum())-1))
      assert row['moment_residual']<1e-7 and row['collision_relative']<1e-7 and row['energy_gap']<1e-10
      for akey,val in [('n',n1),('w',w),('A',A),('z',z),('after',af),('reference',rf),('inferred',n),('truth',truth)]:out[k+'_'+akey]=val
   row.setdefault('feasible',False);row['seconds']=time.monotonic()-t0;out[k+'_target']=target;rows.append(row);print(json.dumps(row),flush=True)
 np.savez_compressed(D/'MULTIBEAM.npz',**out);(D/'MULTIBEAM.json').write_text(json.dumps(dict(rows=rows,source_sha=sha(V/'CONE.npz'),basis_sha=sha(U/'basis.rs'),binary_sha=bs,seconds=time.monotonic()-start,scope='synthetic 3/4 positive polarized delta beams plus isotropic background, low scalar harmonic moments only support inference, full spin cone/collision independent checks; five-beam coplanar smooth negative controls; not a general inversion theorem'),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
