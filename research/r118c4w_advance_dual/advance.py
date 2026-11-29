"""Separate native advance residual and work increments instead of subtracting total energy."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';ld=np.longdouble
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(a):return float(np.sqrt(np.sum(abs(a)**2,dtype=ld)))
def rel(a,b):return norm(a-b)/max(norm(b),1e-300)
def parse(f):
 vals={};trace={};pending=[];chem=[];sec=[];role=None;last=None;errors=[]
 for l in f.read_text().splitlines():
  if l.startswith('C4W_TRIAL,'):role=l.split(',')[1]
  elif l.startswith(('C4W_PRIM,','C4W_THERM,')):
   k,*v=l.split(',');pending.append((role,k,np.array(v,dtype=ld)))
  elif l.startswith('C4M_CHEM,'):chem.append(np.array(l.split(',')[1:],dtype=ld))
  elif l.startswith('C4W_SEC,'):sec.append(np.array(l.split(',')[1:],dtype=ld))
  elif l.startswith('C4M_ADVANCE,'):
   v=np.array(l.split(',')[1:],dtype=ld);p=np.stack([x for role,k,x in pending if role in ['first','fine'] and k=='C4W_PRIM']);t=np.stack([x for role,k,x in pending if role in ['first','fine'] and k=='C4W_THERM']);z=np.stack(sec)
   assert p.shape==(4,6) and t.shape==(4,6) and z.shape==(2,14)
   assert len(chem)==4
   c0=next(x for x in chem if x[1]==0);c1=next(x for x in chem if x[1]==2)
   boundary=c1[13]-c0[13];raw=np.array([p[:,4].sum(),t[:,4].sum(),z[:,10].sum(),z[:,11].sum(),boundary]);stable=np.array([p[:,5].sum(),t[:,5].sum(),z[:,10].sum(),z[:,11].sum(),boundary]);last=(raw,stable);pending=[];chem=[];sec=[]
  elif l.startswith('PROBE,'):
   z=l.split(',');key=z[1],float(z[2]);vals[key]=np.array(z[3:],dtype=ld)
   if z[1].startswith('advance_'):assert last is not None;trace[key]=last
  elif l.startswith(('PROBE_ERROR,','ADVANCE_ERROR,')):
   errors.append(l);pending=[];chem=[];sec=[];last=None
 return vals,trace,errors
def main():
 b=json.loads((D/'BUILD.json').read_text());r=json.loads((D/'RETRY_BUILD.json').read_text());assert b['exit']==r['exit']==0 and all(b['parity'].values()) and all(r['parity'].values())
 v0,t0,e0=parse(D/'NATIVE.log');v1,t1,e1=parse(D/'RETRY_NATIVE.log');assert np.array_equal(v0['advance_base',0.],v1['advance_base',0.]) and np.array_equal(v0['old',0.],v1['old',0.])
 assert len(e0)==8 and not e1,(e0,e1)
 old=v0['old',0.];base=v0['advance_base',0.];a=np.genfromtxt(E/'base_external.csv',names=True,delimiter=',',dtype=ld)[-1];fac=a['nh_m3']*ld('1.602176634e-19')/(3*ld('299792458')**2*ld('2.1842852410855023e-18')**2/(8*ld(np.pi)*ld('6.67430e-11')))
 arr={'old':old,'base':base,'fac':np.array(fac)};rows=[];conv=[];ix=[9,12,13,14,15,16,17,10,11]
 for tag in ['H','HeII','thermal','primary','cool','dg']:
  v,t=(v1,t1) if tag in ['cool','dg'] else (v0,t0);rs=[]
  for ep in [.003,.001]:
   den=2*ld(str(ep));before=(v['before_'+tag,ep]-v['before_'+tag,-ep])/den;after=(v['advance_'+tag,ep]-v['advance_'+tag,-ep])/den;increment=after-before
   dr=(t['advance_'+tag,ep][0]-t['advance_'+tag,-ep][0])/den;ds=(t['advance_'+tag,ep][1]-t['advance_'+tag,-ep][1])/den
   # Separate exact component sums at the represented precision; actual state roundoff remains.
   Rin=np.sum(before[1:6],dtype=ld)-before[6]+before[7];dR=np.sum(increment[1:6],dtype=ld)-increment[6]+dr.sum();dR_stable=np.sum(increment[1:6],dtype=ld)-increment[6]+ds.sum()
   predicted=fac*(Rin+dR-before[7]-dr.sum());stable_pred=fac*(Rin+dR_stable-before[7]-ds.sum());rho_work=-fac*(before[7]+ds.sum());native=after[9];row=dict(tag=tag,eps=ep,input_balance_rho=float(before[9]),rho_direct=float(native),rho_predicted=float(predicted),rho_work_only=float(rho_work),rho_residual=float(fac*(Rin+dR_stable)),rho_identity_abs=float(abs(predicted-native)),rho_stable_identity_abs=float(abs(stable_pred-native)),ledger_increment_difference=float(abs(dR-increment[8])),work_increment_abs=float(abs(dr.sum()-increment[7])),stable_work_difference=float(abs(ds.sum()-dr.sum())),pressure_norm=norm(after[12:18]),electron=float(after[10]),photon=float(after[11]),gas_out=after[18:21].astype(float).tolist(),work_parts=ds.astype(float).tolist());rows.append(row);rs.append(after[ix]);arr[f'{tag}_{ep:g}_before']=before;arr[f'{tag}_{ep:g}_after']=after;arr[f'{tag}_{ep:g}_increment']=increment;arr[f'{tag}_{ep:g}_work_raw']=dr;arr[f'{tag}_{ep:g}_work_stable']=ds;print(json.dumps(row),flush=True)
  c=dict(tag=tag,full=rel(rs[0],rs[1]),rho=rel(rs[0][:1],rs[1][:1]),pressure=rel(rs[0][1:7],rs[1][1:7]),ne=rel(rs[0][7:8],rs[1][7:8]),photon=rel(rs[0][8:9],rs[1][8:9]));conv.append(c);print(json.dumps(c),flush=True)
 out=dict(rows=rows,convergence=conv,advance_columns=6,native_probe_count_first=len(v0),native_probe_count_retry=len(v1),first_rejected=e0,retry_rejected=e1,source_hash={f:sha(D/f) for f in ['NATIVE.log','RETRY_NATIVE.log','BUILD.json','RETRY_BUILD.json']},scope='actual native full last-interval balanced coordinate secants, independent substep work increments and component residual differences; no arbitrary-state analytic Jacobian or residual-free physical density guarantee')
 np.savez_compressed(D/'ADVANCE.npz',**arr);(D/'ADVANCE.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
