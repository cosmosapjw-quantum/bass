"""Actual calibrated scalar Legendre kernel contraction under unresolved beam merge.
Rank ambiguity is distinct from accuracy of a finite band-limited observable."""
from pathlib import Path
import numpy as np,mpmath as mp,json,hashlib
D=Path(__file__).resolve().parent;mp.mp.dps=70
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def mvec(x):return [mp.mpf(float(v)) for v in x]
def norm(x):return mp.sqrt(mp.fsum(v*v for v in x))
def unit(x):
 r=norm(x);return [v/r for v in x]
def dot(a,b):return mp.fsum(x*y for x,y in zip(a,b))
def leg(t):
 x=[mp.mpf(1),t]
 for l in range(2,7):x.append(((2*l-1)*t*x[-1]-(l-1)*x[-2])/l)
 return x
def main():
 Kp=D/'native_snapshot/INTEGRATED.npz';q=np.load(Kp);P=q['P8'].sum((2,3));assert P.shape==(459,7)
 active=P[:,0]>0;C=P[active]/P[active,:1];assert np.max(abs(C))<=1+1e-13
 # These are Legendre-projected scalar observables, not a positive pointwise reconstruction.
 l=np.arange(7);C=C*(2*l+1)
 owner=D.parent/'r118c4t_owner_spin/OWNER.npz';a=np.load(owner);n0=a['n'];w0=a['w'];w0=w0/w0.sum()
 rng=np.random.default_rng(19);n=rng.normal(size=(8,3));n/=np.linalg.norm(n,axis=1)[:,None]
 rows=[];arr={}
 for rank in [3,5,8]:
  w=np.arange(1,rank+1,dtype=float);w/=w.sum()
  w1,w2=map(mp.mpf,w[:2]);W=w1+w2
  for sep in [.1,.001,1e-5,1e-7]:
   v=n[:rank].copy();e=np.cross(v[0],[1,0,0]);e/=np.linalg.norm(e);v[1]=np.cos(sep)*v[0]+np.sin(sep)*e
   u1,u2=map(lambda v:unit(mvec(v)),v[:2]);m=[w1*a+w2*b for a,b in zip(u1,u2)];nh=unit(m)
   deficit=w1*w2*mp.fsum((a-b)**2 for a,b in zip(u1,u2))/(W+norm(m))
   M1=l*(l+1)/2;M2=(l-1)*l*(l+1)*(l+2)/8;B=(M1+M2)*float(deficit)
   for label,dirs,weights in [('actual_ray_grid',n0,w0),('single_actual_ray',n0[7:8],np.ones(1))]:
    delta=[mp.mpf(0)]*7
    for direction,wt in zip(dirs,weights):
     t=unit(mvec(direction));a,b,c=leg(dot(u1,t)),leg(dot(u2,t)),leg(dot(nh,t));wt=mp.mpf(float(wt))
     for i in range(7):delta[i]+=wt*(w1*a[i]+w2*b[i]-W*c[i])
    dd=np.array(list(map(float,delta)));dd[0]=0. # exact mass equality
    assert np.all(abs(dd)<=B*(1+1e-12)+1e-65)
    err=C@dd;bounds=abs(C)@B;ratio=float(np.max(abs(err)/np.maximum(bounds,1e-300)))
    assert ratio<=1+1e-12
    key=f'{rank}_{sep:g}_{label}';arr[key+'_moments']=dd;arr[key+'_errors']=err;arr[key+'_bounds']=bounds
    rows.append(dict(rank=rank,separation=sep,target=label,actual_pairs=int(active.sum()),max_normalized_observable_error=float(max(abs(err))),max_bound=float(max(bounds)),max_ratio=ratio,weighted_direction_deficit=float(deficit),max_moment_error=float(max(abs(dd)))))
 (D/'ANGULAR.json').write_text(json.dumps(dict(rows=rows,kernel_sha=sha(Kp),angular_source_sha=sha(owner),scope='controlled near-coincident beam pair, actual calibrated scalar Legendre coefficients up to l6; analytic upper bound on contraction error, not rank upper bound or full spin transport'),indent=2)+'\n')
 np.savez_compressed(D/'ANGULAR.npz',**arr)
 for sep in [.1,.001,1e-5,1e-7]:
  a=[r for r in rows if r['separation']==sep and r['target']=='single_actual_ray'];print(sep,max(r['max_normalized_observable_error'] for r in a),max(r['max_bound'] for r in a),max(r['max_ratio'] for r in a))
if __name__=='__main__':main()
