"""Matched source snapshot plus two actual withheld donor temperatures.
Exact same C4AA compiler; no extrapolation of normalized conductance."""
from pathlib import Path
import sys,json,hashlib,subprocess as sp,os,time
import numpy as np
from scipy.constants import c
D=Path(__file__).resolve().parent;H=Path.home();R=H/'Downloads/htt_r109_original_rec';Y=D.parent/'r118c4aa_calibrated_source';E=R/'research/r118c4ab_owner_decomposition'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def normalized(z,key):
 return z[key]/(float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral']))
def main():
 owner=json.loads((E/'OWNERS.json').read_text())
 binding=json.loads((Y/'SOURCE_BINDING.json').read_text())
 compiler=Y/'compiler.py';assert sha(compiler)==binding['generated_compiler']
 for f,h in binding['sources'].items():assert sha(R/f)==h
 sys.path.insert(0,str(R/'research/r118c4w_constraint_h'));from finite_h import context
 ct=context(128);hist=R/'research/r118c4y_physical_owner/physical_updated.npz';a=np.load(hist);assert sha(hist)==binding['history_sha']
 states=[dict(name='native_snapshot',T=owner['Tm'],nHI=owner['nHI_m3'],Tr=owner['Tr'],source_z=owner['source_z'])]
 for i in [443,1329]:
  u=float(a['u'][i]);x,T=a['y'][i]*[1,3000];_,nh=ct.model.cosmology(np.expm1(-u));states.append(dict(name='holdout'+str(i),index=i,T=float(T),Tr=float(ct.model.tcmb0_K*np.exp(-u)),nHI=float(nh*(1-x)),u=u))
 for s in states:
  root=D/s['name'];cmd=[sys.executable,str(compiler),'--rec',str(R),'--out',str(root),'--workers','4','--temperature',repr(s['T']),'--neutral',repr(s['nHI'])]
  with (D/(s['name']+'.log')).open('w') as f:r=sp.run(cmd,stdout=f,stderr=sp.STDOUT,env=os.environ|dict(OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1'),timeout=240)
  assert r.returncode==0
  j=json.loads((root/'SOURCE_RESULTS.json').read_text());assert j['samples']==73304 and j['pairs']==459 and j['max_marginal']<1e-10 and sha(root/'INTEGRATED.npz')==j['sha']
  s.update(compile=j)
  print(s['name'],s['T'],s['nHI'],j['elapsed'],flush=True)
 old=[(x['T'],np.load(Y/x['name']/'INTEGRATED.npz')) for x in binding['states'][1:]];old.sort(key=lambda x:x[0])
 results=[]
 for s in states:
  q=np.load(D/s['name']/'INTEGRATED.npz');T=s['T'];j=int(np.searchsorted([x[0] for x in old],T));assert 0<j<len(old)
  t0,a0=old[j-1];t1,a1=old[j];w=(T-t0)/(t1-t0);assert 0<=w<=1
  row=dict(name=s['name'],T=T,T_bracket=[t0,t1],weight=w,errors={})
  for key in ['Q1','Q2','Q4','Q8','P8']:
   r=normalized(q,key);l=(1-w)*normalized(a0,key)+w*normalized(a1,key)
   assert np.array_equal(q['pairs'],a0['pairs']) and np.array_equal(q['bounds'],a0['bounds'])
   if key!='P8':assert l.min()>=0
   row['errors'][key]=dict(linear_rel=rel(l,r),nearest_rel=rel(normalized(a0 if w<.5 else a1,key),r))
  results.append(row)
  print('interpolation',row,flush=True)
 j=dict(compiler_sha=sha(compiler),source_binding_sha=sha(Y/'SOURCE_BINDING.json'),owner_sha=sha(E/'OWNERS.json'),states=states,interpolation=results,scope='actual held-out source state tests, interpolation of density-normalized conductance at fixed dimensionless support, not a certified uniform error or live time evolution')
 (D/'STATES.json').write_text(json.dumps(j,indent=2)+'\n')
if __name__=='__main__':main()
