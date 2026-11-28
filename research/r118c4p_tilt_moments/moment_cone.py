"""Continuum moment cone vs finite ray grid: exact proof plus separating examples."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.optimize import linprog
D=Path(__file__).resolve().parent
def main():
 z=np.load(D/'SCREENS.npz')['0_+0_0'];n=z[:,:3];w=z[:,3];f=np.c_[n,n[:,0]**2-n[:,2]**2,n[:,1]**2-n[:,2]**2,n[:,0]*n[:,1],n[:,0]*n[:,2],n[:,1]*n[:,2]]
 def test(delta):
  a=np.array([0.,0.,1.]);q=(1-delta)*a;P=(1-delta)*np.outer(a,a)+delta*np.eye(3)/3
  M=np.block([[np.ones((1,1)),q[None,:]],[q[:,None],P]])
  t=np.r_[q,P[0,0]-P[2,2],P[1,1]-P[2,2],P[0,1],P[0,2],P[1,2]]
  lp=linprog(np.zeros(len(n)),A_eq=np.vstack([np.ones(len(n)),f.T]),b_eq=np.r_[1.,t],bounds=(0,None),method='highs')
  return dict(delta=delta,min_eigenvalue=float(np.linalg.eigvalsh(M)[0]),qz=float(q[2]),max_grid_nz=float(n[:,2].max()),separating_gap=float(q[2]-n[:,2].max()),grid_feasible=bool(lp.success),lp_status=lp.status)
 rows=[test(d) for d in [0.,.001,.01,.05,.1,.25,.5,1.]]
 assert rows[1]['min_eigenvalue']>0 and rows[1]['separating_gap']>0 and not rows[1]['grid_feasible']
 assert rows[-1]['grid_feasible']
 (D/'MOMENT_CONE.json').write_text(json.dumps(dict(rows=rows,screen_sha=hashlib.sha256((D/'SCREENS.npz').read_bytes()).hexdigest(),scope='continuum moment feasibility: M PSD, M00=tr spatial M=1; finite grid necessary linear inequality qz<=max n_z. Exact proof in C8.md.'),indent=2,allow_nan=False)+'\n')
 print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
