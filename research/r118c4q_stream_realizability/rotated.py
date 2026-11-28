"""Moment-preserving rotated native quadrature enrichment, not just point insertion."""
from pathlib import Path
import numpy as np,json,hashlib,itertools
from study import fit,feat
D=Path(__file__).resolve().parent
def rot(a,b):
 v=np.cross(a,b);c=a@b
 K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
 return np.eye(3)+K+K@K/(1+c)
def quadrature(n,w):
 # isotropic normalized measure: all odd moments vanish; 2nd and 4th tensors known.
 w=w/w.sum();I=np.eye(3);P=np.einsum('i,ij,ik->jk',w,n,n)
 Q=np.einsum('i,ij,ik,il,im->jklm',w,n,n,n,n)
 exact=(np.einsum('ij,kl->ijkl',I,I)+np.einsum('ik,jl->ijkl',I,I)+np.einsum('il,jk->ijkl',I,I))/15
 return dict(first=float(np.linalg.norm(w@n)),second=float(np.linalg.norm(P-I/3)),third=float(np.linalg.norm(np.einsum('i,ij,ik,il->jkl',w,n,n,n))),fourth=float(np.linalg.norm(Q-exact)))
def main():
 z=np.load(D/'SCREENS.npz')['0_+0_0'];n=z[:,:3];w=z[:,3];w/=w.sum();rows=[];base=quadrature(n,w)
 for k,u in enumerate([np.array([0.,0.,1.]),np.array([.4,.7,.2]),np.array([.2,-.3,.9]),np.array([1.,1.,1.])]):
  u=u/np.linalg.norm(u);j=int(np.argmax(n@u));R=rot(n[j],u);nr=n@R.T;en=np.r_[n,nr];ew=np.r_[w/2,w/2];q=quadrature(en,ew);assert max(q.values())<1e-12
  for delta in [.1,.01,.001]:
   t=(1-delta)*feat(u[None,:])[0];mix=delta*ew;mix[len(n)+j]+=1-delta;witness=float(np.linalg.norm(mix@feat(en)-t));assert witness<1e-12 and mix.min()>0
   result=fit(en,ew,t)
   rows.append(dict(direction=k,delta=delta,quadrature=q,witness_residual=witness,witness_min_probability=float(mix.min()),fit=result,rotation_orthogonality=float(np.linalg.norm(R.T@R-np.eye(3)))))
   assert result['feasible'] and result['margin']>0
 (D/'ROTATED.json').write_text(json.dumps(dict(rows=rows,base_quadrature=base,source_sha=hashlib.sha256((D/'SCREENS.npz').read_bytes()).hexdigest(),scope='union of two equally weighted rotated native quadratures, exact degree<=4 moments checked; positive explicit distribution, not production harmonic transform'),indent=2,allow_nan=False)+'\n')
 print(json.dumps(dict(rows=rows,base_quadrature=base),indent=2))
if __name__=='__main__':main()
