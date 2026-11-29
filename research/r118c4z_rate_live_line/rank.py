"""Rank-adaptive spherical scalar moments, degree <=6. Planted directions used only for scoring."""
from pathlib import Path
import json,numpy as np
from scipy.linalg import eigh
from scipy.optimize import linear_sum_assignment
D=Path(__file__).resolve().parent
def basis(d):return [(i,j,k) for k in [0,1] for i in range(d+1-k) for j in range(d+1-k-i)]
def V(n,b):return np.prod(n[:,None,:]**np.array(b)[None,:,:],axis=2)
def iso_grid():
 x,w=np.polynomial.legendre.leggauss(16);p=np.arange(40)*2*np.pi/40;n=np.array([[np.sqrt(1-z*z)*np.cos(a),np.sqrt(1-z*z)*np.sin(a),z] for z in x for a in p]);return n,np.repeat(w/80,40)
def gram(n,w,b):v=V(n,b);return v.T@(w[:,None]*v)
def run(n,w,delta,noise):
 ng,wg=iso_grid();b3=basis(3);b2=basis(2);rng=np.random.default_rng(94)
 M0=gram(ng,wg,b3);M=delta*M0+(1-delta)*gram(n,w,b3)
 if noise:
  # Perturb moments coherently by degree, not arbitrary matrix entries.
  z=rng.normal(size=len(ng));z-=wg@z;M+=noise*gram(ng,wg*z,b3)
 ev=eigh(M,M0,eigvals_only=True);d=float(ev[0]);M=(M-d*M0)/(1-d)
 index=[b3.index(b) for b in b2];G=M[np.ix_(index,index)];G0=M0[np.ix_(index,index)]
 e3=eigh(M,M0,eigvals_only=True);e2,U=eigh(G,G0);tau=max(1e-10,50*noise);r=int(np.sum(e2>tau));r3=int(np.sum(e3>tau))
 o=dict(delta_est=d,rank2=r,rank3=r3,smallest_retained=float(e2[-r]) if r else 0.,delta_error=abs(d-delta))
 if r==0 or r!=r3 or r>=len(b2):return o|dict(status='rank_refused')
 W=U[:,-r:]/np.sqrt(e2[-r:]);mats=[]
 for j in range(3):
  shifted=[tuple(b[k]+int(k==j) for k in range(3)) for b in b2]
  # Reduce z^2 via sphere identity before retrieving degree<=3 basis column.
  C=np.zeros((len(b2),len(b3)))
  for i,b in enumerate(shifted):
   if b[2]<=1:C[i,b3.index(b)]=1
   else:
    v=(b[0],b[1],b[2]-2)
    for bb,s in [(v,1),((v[0]+2,v[1],v[2]),-1),((v[0],v[1]+2,v[2]),-1)]:C[i,b3.index(bb)]+=s
  J=W.T@M[index,:]@C.T@W;mats.append((J+J.T)/2)
 _,Q=np.linalg.eigh(mats[0]+np.sqrt(2)*mats[1]+np.sqrt(3)*mats[2]);n1=np.stack([np.diag(Q.T@J@Q) for J in mats],axis=1)
 c=V(n1,b3).T;target=M[:,b3.index((0,0,0))];w1=np.linalg.lstsq(c,target,rcond=None)[0];res=float(np.linalg.norm(gram(n1,w1,b3)-M)/np.linalg.norm(M));sphere=float(np.max(abs(np.linalg.norm(n1,axis=1)-1)))
 status='accepted' if res<max(1e-8,500*noise) and sphere<1e-6 and np.min(w1)>0 else 'heldout_refused'
 o|=dict(status=status,moment_residual=res,sphere_defect=sphere,min_weight=float(np.min(w1)))
 if len(n1)==len(n):
  dist=np.linalg.norm(n1[:,None,:]-n[None,:,:],axis=2);i,j=linear_sum_assignment(dist);o['direction_error']=float(dist[i,j].max())
 return o
def main():
 rng=np.random.default_rng(19);n=rng.normal(size=(8,3));n/=np.linalg.norm(n,axis=1)[:,None];rows=[]
 for r in [3,4,5,6,7,8]:
  w=rng.uniform(.5,1.5,r);w/=w.sum()
  for eps in [None,1e-1,1e-3,1e-5,1e-7]:
   v=n[:r].copy()
   if eps is not None:
    e=np.cross(v[0],[1,0,0]);e/=np.linalg.norm(e);v[1]=np.cos(eps)*v[0]+np.sin(eps)*e
   for noise in [0.,1e-12]:
    a=run(v,w,.02,noise);rows.append(dict(r=r,separation=eps,noise=noise,**a))
 out=dict(rows=rows,scope='controlled scalar spherical degree-six moment inversion, no native l6 spin constraint; rank and held-out Gram checks, not general uniqueness')
 (D/'RANK.json').write_text(json.dumps(out,indent=2)+'\n')
 print('accepted',sum(r['status']=='accepted' for r in rows),'of',len(rows));print('generic',[(r['r'],r['noise'],r['status'],r.get('direction_error')) for r in rows if r['separation'] is None])
if __name__=='__main__':main()
