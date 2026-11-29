"""Controlled spherical moment noise experiments. Weyl rank LOWER bound only."""
from pathlib import Path
import sys,json,math,hashlib
import numpy as np
from scipy.linalg import cholesky,solve_triangular
from scipy.special import factorial2
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4z_rate_live_line';sys.path.insert(0,str(Y))
from rank import basis,V,iso_grid,gram
def iso(b):
 def m(p):
  if any(x%2 for x in p):return 0.
  num=math.prod(math.prod(range(1,x,2)) for x in p)
  return num/math.prod(range(1,sum(p)+2,2))
 return np.array([[m(tuple(x+y for x,y in zip(a,c))) for c in b] for a in b])
def whiten(G,L):
 v=solve_triangular(L,G,lower=True);w=solve_triangular(L,v.T,lower=True).T;return (w+w.T)/2
def main():
 rng=np.random.default_rng(19);n=rng.normal(size=(8,3));n/=np.linalg.norm(n,axis=1)[:,None];ng,wg=iso_grid();noise_dir=np.random.default_rng(94).normal(size=len(ng));noise_dir-=wg@noise_dir
 rows=[];arr={}
 for deg in [2,3]:
  b=basis(deg);M0=iso(b);L=cholesky(M0,lower=True);gerr=float(np.linalg.norm(gram(ng,wg,b)-M0,np.inf));assert gerr<1e-13
  noise_gram=whiten(gram(ng,wg*noise_dir,b),L)
  for r in [3,5,8]:
   w=np.arange(1,r+1,dtype=float);w/=w.sum()
   for sep in [.1,.001,1e-5,1e-7]:
    v=n[:r].copy();e=np.cross(v[0],[1,0,0]);e/=np.linalg.norm(e);v[1]=np.cos(sep)*v[0]+np.sin(sep)*e
    B=whiten(.02*M0+.98*gram(v,w,b),L);ev=np.linalg.eigvalsh(B);truegap=float(ev[-r]-.02)
    # Known noise-generating Gram, Frobenius upper bound, plus conservative *diagnostic* FP allowance.
    # This is not a certified bound on arbitrary experimental noise or LAPACK roundoff.
    for noise in [0.,1e-14,1e-12,1e-10]:
     E=noise*noise_gram;obs=np.linalg.eigvalsh(B+E);budget=float(np.linalg.norm(E,'fro')+64*np.finfo(float).eps*max(1,np.linalg.norm(B,'fro')))
     d=obs-obs[0];lower=int(np.sum(d>2*budget));assert lower<=r
     rows.append(dict(degree=deg,r=r,separation=sep,noise=noise,gap_true=truegap,noise_budget=budget,rank_lower=lower,unresolved_multiplicity=r-lower,observed_gap_at_r=float(d[-r]),rank_resolved_in_planted_case=lower==r))
     arr[f'{deg}_{r}_{sep}_{noise}']=obs
 out=dict(rows=rows,scope='known coherent moment noise, exact uniform sphere moment formulas, floating Weyl lower-rank test with diagnostic roundoff allowance; rank upper bound requires model assumption, no certified arbitrary data uniqueness')
 (D/'RANK_BOUND.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(D/'RANK_BOUND.npz',**arr)
 print('cases',len(rows),'full planted rank lower bound',sum(r['rank_resolved_in_planted_case'] for r in rows),flush=True)
 for q in [.1,.001,1e-5,1e-7]:
  z=[r for r in rows if r['separation']==q];print(q,sum(r['rank_resolved_in_planted_case'] for r in z),len(z),flush=True)
if __name__=='__main__':main()
