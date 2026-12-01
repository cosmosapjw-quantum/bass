from pathlib import Path
import numpy as np,json
from scipy.integrate import solve_ivp
from dual_math import transfer_det
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4at_wing_budget'
z=np.load(Y/'TRANSFER.npz');rows=[]
for name in z.files:
 f,y=map(float,name[1:].split('_y'));M=z[name];det=transfer_det(.001,y);sv=np.linalg.svd(M,compute_uv=False)
 def rhs(t,v):
  q=np.exp(t);A=np.array([[0,1],[-1.6*f/(1+q),-(2+3*q)/(2*(1+q))]])
  return (A@v.reshape(2,2)).ravel()
 ans=solve_ivp(rhs,(np.log(.001),np.log(y)),np.eye(2).ravel(),method='DOP853',rtol=2e-13,atol=2e-15)
 assert ans.success
 diff=float(np.max(abs(M-ans.y[:,-1].reshape(2,2))));assert diff<2e-10
 rows.append(dict(f=f,y=y,det_exact=float(det),det_numeric=float(np.linalg.det(M)),sigma_max=float(sv[0]),sigma_min=float(sv[1]),condition=float(sv[0]/sv[1]),singular_product_relative=float(abs(sv.prod()-det)/det),independent_integrated_maxabs=diff))
(D/'TRANSFER_CONDITION.json').write_text(json.dumps(dict(scope='prescribed R153 homogeneous scalar transfer, not full Bianchi nonlinear stability',rows=rows),indent=2));print('TRANSFER',max(v['independent_integrated_maxabs'] for v in rows),max(v['condition'] for v in rows))
