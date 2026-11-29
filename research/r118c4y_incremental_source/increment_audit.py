"""Independent numerical checks on frozen-prepared native source observations."""
from pathlib import Path
import numpy as np,json,hashlib,mpmath as mp
D=Path(__file__).resolve().parent;src=D/'NATIVE.log'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 b={};r=[];arr={};mp.mp.dps=70
 fhe=.2454/(4*(1-.2454));chi=np.array([13.598434599702,fhe*24.587389011,fhe*(24.587389011+54.41776),1.])
 for l in src.read_text().splitlines():
  v=l.split(',')
  if v[0]=='C4Y_BASE':
   id=int(v[1]);a=np.array(v[5:],float);assert len(a)==55
   x,old,sc,g,o,defect=a[:4],a[4:8],a[8:12],a[12:16],a[16:19],a[19:23];A=a[23:].reshape(2,4,4);gain=np.linalg.norm(np.eye(4)-A[1],np.inf);assert gain<1 and abs(gain-float(v[4]))<1e-15
   b[id]=dict(x=x,old=old,sc=sc,g=g,o=o,defect=defect,A=A,gain=gain,cond=float(np.linalg.cond(A[1],np.inf)),jacobian_step_gap=float(np.linalg.norm(A[0]-A[1],np.inf)),source_energy_identity=float(chi@g+o[0]-o[1]-o[2]),source_energy_relative=float(abs(chi@g+o[0]-o[1]-o[2])/max(abs(o[2]),1e-300)))
   arr[str(id)+'_base']=a
  if v[0]=='C4Y_ROOT':
   id,j,amp,nit=int(v[1]),int(v[2]),float(v[3]),int(v[4]);a=np.array(v[5:],float);assert len(a)==23;lin,d,actual,res,dg,obs=a[:4],a[4:8],a[8:12],a[12:16],a[16:20],a[20:23];q=b[id];sc=q['sc'];A=q['A'][1];rhs=np.eye(4)[j]*amp;assert np.max(abs(d-rhs-dg/sc-res))<amp*1e-14
   mm=mp.matrix(A.tolist());rr=mp.matrix(rhs.tolist());exact=mp.lu_solve(mm,rr);cert=float(max(abs(mp.mpf(lin[i])-exact[i]) for i in range(4)));rmp=rr-mm*mp.matrix(lin.tolist());bound=float(max(abs(x) for x in rmp)/(1-mp.mpf(q['gain'])));assert cert<=bound*1.000000001+1e-80
   # Only the represented linear operator has the residual bound; nonlinear/FD model errors are separate.
   r.append(dict(id=id,axis=j,amplitude=amp,iterations=nit,linear_error_mp=cert,represented_linear_bound=bound,root_residual_scaled=float(np.max(abs(res))/amp),linear_vs_nonlinear=float(np.max(abs(lin-d))/amp),rounded_increment_error=float(np.max(abs(actual-d))/amp),source_increment_relative=float(np.max(abs(dg/sc))/amp),energy_increment_residual=float(chi@dg+obs[0]-obs[1]-obs[2]),energy_increment_scale=float(np.max(abs(np.r_[chi*dg,obs]))),energy_increment_relative=float(abs(chi@dg+obs[0]-obs[1]-obs[2])/max(np.max(abs(np.r_[chi*dg,obs])),1e-300)),rounded_zero_components=int(np.count_nonzero(actual==0))))
   arr[f'{id}_{j}_{amp:g}']=a
 assert len(b)==2 and len(r)==18;assert all(x['root_residual_scaled']<2e-11 for x in r);assert not any(x.startswith(('C4Y_REFUSED','C4Y_ERROR')) for x in src.read_text().splitlines())
 rows=[dict(id=i,**{k:v for k,v in q.items() if k not in ['x','old','sc','g','o','defect','A']}) for i,q in b.items()]
 out=dict(contexts=rows,roots=r,source_sha=sha(src),increment_source_sha=sha(D/'increment.inc'),scope='actual source increments on fixed prepared contexts, represented scaled linear solve mp residual witness, nonlinear FD and native rounded source evaluation separately; not full Coupler derivative')
 np.savez_compressed(D/'INCREMENT.npz',**arr);(D/'INCREMENT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(rows,indent=2))
 for a in [1e-3,1e-8,1e-13]:
  z=[q for q in r if q['amplitude']==a];print(a,{k:max(x[k] for x in z) for k in ['root_residual_scaled','linear_vs_nonlinear','rounded_increment_error','energy_increment_residual','energy_increment_relative','represented_linear_bound']})
if __name__=='__main__':main()
