"""Infer two-beam support from low moments only; no externally supplied beam directions."""
from pathlib import Path
import sys,json,time,subprocess as sp,tempfile,numpy as np
D=Path(__file__).resolve().parent;W=D.parent/'r118c4w_advance_dual';V=D.parent/'r118c4v_material_cone';U=D.parent/'r118c4u_live_direction';B=D.parents[1]/'_rustcore'
from blind import basis,weights,constraints,cone,screen,stokes,cell,norm,rel,sha
def recover(t):
 I=float(t[0]);m=t[1:4]/I;xx,yy,xy,xz,yz=t[4:9]/I;P=np.array([[xx,xy,xz],[xy,yy,yz],[xz,yz,1-xx-yy]])
 eig=np.linalg.eigvalsh(P);delta=3*eig[0]
 if not 0<=delta<1-1e-10:return None,dict(delta=float(delta),status='outside hypothesis')
 c=m/(1-delta);C=(P-delta*np.eye(3)/3)/(1-delta)-np.outer(c,c)
 e,Q=np.linalg.eigh(C);err=norm(e[:2])/max(abs(e[2]),1e-300)
 if e[2]<=0 or err>1e-9:return None,dict(delta=float(delta),rank1_error=float(err),status='rank-one chord rejected')
 q=Q[:,-1];b=c@q;h=np.sqrt(max(0.,b*b+1-c@c));ts=np.array([-b+h,-b-h]);n=c+ts[:,None]*q;n/=np.linalg.norm(n,axis=1)[:,None]
 w=np.array([-ts[1],ts[0]])/(ts[0]-ts[1]);res=max(norm(w@n-c),norm(np.einsum('n,ni,nj->ij',w,n,n)-(P-delta*np.eye(3)/3)/(1-delta)))
 if w.min()<0 or res>1e-9:return None,dict(delta=float(delta),rank1_error=float(err),moment_error=res,status='chord rejected')
 return n,dict(delta=float(delta),rank1_error=float(err),moment_error=res,inferred_weights=w.tolist(),status='recovered')
def main():
 a=np.load(V/'CONE.npz');A0=a['A_0'];n0=a['n_0'];w0=a['w_0'];Q0=constraints(A0,n0);q0=Q0@(w0/w0.sum());rows=[];arr={}
 with tempfile.TemporaryDirectory(prefix='c4x_infer_') as tmp:
  exe=Path(tmp)/'basis';lib=B/'target/release/deps/libbianchi_rustcore.rlib';sp.run(['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(U/'basis.rs'),'-o',str(exe)],check=True,timeout=120);bs=sha(exe)
  for k in ['two_beam_002','two_beam_0001','smooth']:
   target=a[k+'_target'];t0=time.monotonic();n,meta=recover(target);row=dict(case=k,**meta)
   if n is not None:
    n1=np.r_[n0,n];A=np.concatenate([A0.reshape(-1,len(n0),3),basis(n,exe,tmp)],axis=1).reshape(A0.shape[0],-1);Q=constraints(A,n1);w,wm=weights(Q,q0,np.r_[w0/w0.mean(),1.,1.]);row['quadrature']=wm
    if w is not None:
     z,cm=cone(A,target,w);row['cone']=cm
     if z is not None:
      X=screen(n1,w,z);Z,_,_=cell(n1,w,X,.7,0.);af=A@stokes(n1,w,Z);nr=a['n_1'];wr=a['w_1'];Zr,_,_=cell(nr,wr,screen(nr,wr,a[k+'_1_continuous']),.7,0.);rf=a['A_1']@stokes(nr,wr,Zr)
      # Only after constructing and solving the target, compare to withheld reference directions.
      d=np.linalg.norm(n[:,None,:]-a['directions'][None,:,:],axis=-1);row.update(feasible=True,rays=len(n1),reference_direction_error=float(np.max(d.min(axis=1))),moment_residual=norm(A@z-target),collision_relative=rel(af,rf),energy_gap=abs(float(np.sum(w*np.trace(Z,axis1=1,axis2=2))/w.sum())-1))
      assert row['moment_residual']<1e-7 and row['energy_gap']<1e-10
      arr[k+'_inferred']=n;arr[k+'_n']=n1;arr[k+'_A']=A;arr[k+'_w']=w;arr[k+'_z']=z;arr[k+'_after']=af;arr[k+'_reference']=rf
   row.setdefault('feasible',False);row['seconds']=time.monotonic()-t0;rows.append(row);print(json.dumps(row),flush=True)
 np.savez_compressed(D/'INFER.npz',**arr);(D/'INFER.json').write_text(json.dumps(dict(rows=rows,source_sha=sha(V/'CONE.npz'),basis_sha=sha(U/'basis.rs'),binary_sha=bs,scope='constructive inverse for two delta beams plus isotropic background using low scalar moments; reference beam positions withheld until posthoc check, smooth case rank rejection; not generic blind support proof'),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
