"""Compare actual graph swap after capture refusal: preserve refusal, use capacity as conditional comparator."""
from pathlib import Path
import json,numpy as np,hashlib,sys,subprocess as sp,os,time,math
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4bb_precision_parent';REC=Path.home()/'Downloads/htt_r109_original_rec/research/r118c4bc_hot_capture'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 sys.path.insert(0,str(REC))
 from hot import run_lane
 old=json.loads((D/'old_live/HOT.json').read_text());new=json.loads((D/'new_live/HOT.json').read_text())
 a,b=[v['rows'][0] for v in [old,new]]
 assert a['status']==b['status']=='REFUSED' and a['steps']==b['steps']==0
 samples=[]
 for q,r in zip(a['refusal']['samples'],b['refusal']['samples']):
  assert q['T_K']==r['T_K']
  samples.append(dict(T_K=q['T_K'],delta_x=r['x']-q['x'],delta_Rtheta=r['Rtheta']-q['Rtheta'],delta_energy_eV_H=r['energy']-q['energy'],delta_capture_eV_H=r['capture']-q['capture']))
 rows=[];raw={}
 for tag,graph in [('old_capacity',Y/'rebase'),('new_capacity',D/'rebase')]:
  report,z=run_lane(tag,graph,True,'capacity',16,False);rows.append(report);raw.update({tag+'_'+k:v for k,v in z.items()})
  (D/(tag.upper()+'_LANE.json')).write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
 n=min(v['steps'] for v in rows);assert n>0
 diffs={}
 for k in ['x','T_K','dy','history']:
  x=raw['old_capacity_'+k][:n+1] if k!='history' else raw['old_capacity_'+k][:n]
  y=raw['new_capacity_'+k][:n+1] if k!='history' else raw['new_capacity_'+k][:n]
  if k!='history':assert np.array_equal(x[0],y[0])
  diffs[k]=dict(shape=list(x.shape),absolute_max=float(np.max(abs(x-y))),relative=float(np.linalg.norm(x-y)/max(np.linalg.norm(x),np.linalg.norm(y),1e-300)),endpoint_max=float(np.max(abs(x[-1]-y[-1]))))
 recoil=[math.fsum(r['thermal']['recoil'] for r in v['rows'][:n]) for v in rows];kin=[math.fsum(r['kinetic'] for r in v['rows'][:n]) for v in rows]
 np.savez_compressed(D/'LIVE_CAPACITY.npz',**raw)
 out=dict(scope='Actual nonlinear same-start graph swap with common hot guard and conditional capacity owner after effective-capture refusal. No claim of physical capture evolution or original closure admission.',capture_refusals=[a,b],capture_sample_differences=samples,capacity_rows=rows,common_steps=n,differences=diffs,recoil=recoil,recoil_delta=recoil[1]-recoil[0],kinetic=kin,raw_sha=sha(D/'LIVE_CAPACITY.npz'),rec_source_sha=sha(REC/'hot.py'),thermal_math_sha=sha(REC/'thermal_math.py'))
 (D/'LIVE.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('LIVE CAPACITY',n,diffs,recoil,kin,flush=True)
if __name__=='__main__':main()
