"""Bounded polarization-aware compression for the Thomson gain operator.
Actual native quadrature/harmonics, controlled near-beam ensembles.
The bound concerns integrated coherency and scattering gain, not the full loss operator.
"""
from pathlib import Path
import hashlib,json
import numpy as np
D=Path(__file__).resolve().parent;P=D.parent/'r118c4t_owner_spin/OWNER.npz'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(a):return float(np.linalg.norm(a))
def skew(v):return np.array([[0.,-v[2],v[1]],[v[2],0.,-v[0]],[-v[1],v[0],0.]])
def rot(axis,theta):
 K=skew(axis);return np.eye(3)+np.sin(theta)*K+2*np.sin(theta/2)**2*(K@K)
def tensor(t,p,theta,degree):
 a=np.cos(theta)*t+np.sin(theta)*p;b=-np.sin(theta)*t+np.cos(theta)*p
 return (1+degree)/2*np.outer(a,a)+(1-degree)/2*np.outer(b,b)
def main():
 z=np.load(P);n=z['n'];w=z['w'];Y=z['Y'][:len(n)];assert Y.shape==(len(n),3,25)
 project=np.eye(3)-n[:,:,None]*n[:,None,:];t0=np.arccos(np.clip(n[:,2],-1,1));ph=np.arctan2(n[:,1],n[:,0]);t=np.c_[np.cos(t0)*np.cos(ph),np.cos(t0)*np.sin(ph),-np.sin(t0)];p=np.c_[-np.sin(ph),np.cos(ph),np.zeros(len(n))]
 def gain(J):
  X=1.5*project@J@project # normalized angular measure w/(4pi)
  I=np.trace(X,axis1=1,axis2=2);Q=np.einsum('ni,nij,nj->n',t,X,t)-np.einsum('ni,nij,nj->n',p,X,p);U=2*np.einsum('ni,nij,nj->n',t,X,p)
  return X,np.einsum('n,nsj,ns->sj',w/(4*np.pi),Y.conj(),np.c_[I,Q+1j*U,Q-1j*U])
 # Orthonormal basis of symmetric tensors for measured linear harmonic operator norm.
 E=[]
 for i in range(3):
  for j in range(i,3):
   a=np.zeros((3,3));a[i,j]=a[j,i]=1 if i==j else 1/np.sqrt(2);E.append(a)
 cols=np.array([gain(a)[1].ravel() for a in E]).T;L=float(np.linalg.norm(np.r_[cols.real,cols.imag],2))
 rng=np.random.default_rng(1067);rows=[];arr={}
 for case in range(12):
  pairs=[];exact=np.zeros((3,3));mass=0.
  for j in range(24):
   m=n[(case*11+5*j)%len(n)].copy();m/=norm(m);tt=t[(case*11+5*j)%len(n)].copy();tt-=m*(m@tt);tt/=norm(tt);pp=np.cross(m,tt);ax=pp
   sep=10**rng.uniform(-7,-1);weight=rng.uniform(.5,1.5);f=rng.uniform(.15,.85);theta0=-f*sep;theta1=(1-f)*sep
   kind=['aligned','opposed','mixed'][j%3];C0=weight*(1-f)*tensor(tt,pp,.13,.93);C1=weight*f*tensor(tt,pp,.13 if kind=='aligned' else .13+np.pi/2 if kind=='opposed' else .68,.93 if kind!='mixed' else .35)
   X0=rot(ax,theta0)@C0@rot(ax,theta0).T;X1=rot(ax,theta1)@C1@rot(ax,theta1).T;J=X0+X1;M=C0+C1;K=skew(ax);S=theta0*C0+theta1*C1
   first=K@S-S@K;rem=2*(theta0**2*norm(C0)+theta1**2*norm(C1));bound=norm(first)+rem
   delta=M-J;assert norm(delta)<=bound+2e-15*weight
   assert np.min(np.linalg.eigvalsh(M))>-1e-14 and abs(np.trace(M)-weight)<1e-14*weight
   pairs.append(dict(kind=kind,sep=sep,w=weight,bound=bound,delta=delta));exact+=J;mass+=weight
  exact/=mass;_,ref=gain(exact);refnorm=norm(ref)
  for eps in [1e-4,1e-6,1e-8]:
   budget=eps*refnorm
   order=sorted(range(len(pairs)),key=lambda i:pairs[i]['bound']);sel=[];bound=0.
   for j in order:
    b=L*pairs[j]['bound']/mass
    if bound+b<=budget:sel.append(j);bound+=b
   # Match the compression count, not a retrospectively chosen tolerance.
   angle=sorted(range(len(pairs)),key=lambda i:pairs[i]['sep'])[:len(sel)]
   for method,ids in [('coherency_bound',sel),('angle_only',angle)]:
    diff=sum((pairs[i]['delta'] for i in ids),np.zeros((3,3)))/mass;J=exact+diff;X,F=gain(J);err=norm(F-ref)/refnorm;b=sum(L*pairs[i]['bound']/mass for i in ids)/refnorm
    assert abs(np.trace(J)-1)<1e-13 and np.min(np.linalg.eigvalsh(J))>=-1e-13 and np.min(np.linalg.eigvalsh(X))>=-1e-13
    if method=='coherency_bound':assert b<=eps*(1+1e-14) and err<=eps+1e-14
    rows.append(dict(case=case,budget=eps,method=method,merged=len(ids),original_rays=48,remaining_rays=48-len(ids),relative_gain_error=err,relative_bound=b,pass_budget=bool(err<=eps+1e-14),selected_kinds=[pairs[i]['kind'] for i in ids]))
    arr[f'{case}_{eps:g}_{method}_J']=J;arr[f'{case}_{eps:g}_{method}_F']=F
  arr[f'{case}_ref']=ref
 out=dict(rows=rows,source_sha=sha(P),gain_norm=L,scope='controlled positive near-ray ensembles, actual native harmonic gain, rigorous tensor remainder bound in exact arithmetic; numerical operator norm and finite precision; not full transport or loss-term bound')
 (D/'ADAPTIVE_POLAR.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');np.savez_compressed(D/'ADAPTIVE_POLAR.npz',**arr)
 for ep in [1e-4,1e-6,1e-8]:
  for mode in ['coherency_bound','angle_only']:
   x=[r for r in rows if r['budget']==ep and r['method']==mode];print(ep,mode,sum(r['merged'] for r in x),sum(r['pass_budget'] for r in x),max(r['relative_gain_error'] for r in x),flush=True)
if __name__=='__main__':main()
