"""Recompile the original 459-pair C2E source at actual REC states.
Only isolated Python module globals are rebound; no production source is edited."""
from pathlib import Path
import subprocess as sp,sys,json,hashlib,os
import numpy as np
D=Path(__file__).resolve().parent;H=Path.home();R=H/'Downloads/htt_r109_original_rec';Y=D.parent/'r118c2e_resolved_mixture'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 src=Y/'refine_source.py';s=src.read_text();a="p.add_argument('--workers',type=int,default=4);";assert s.count(a)==1
 s=s.replace(a,a+"p.add_argument('--temperature',type=float,required=True);p.add_argument('--neutral',type=float,required=True);")
 a="factor=8*np.pi*PCC.dnu/PCC.c**3";assert s.count(a)==1
 s=s.replace(a,"""# Actual source calibration at fixed dimensionless Doppler support.
from scipy.special import kve
PCC.T=args.temperature;PCC.nH=args.neutral
assert PCC.T>0 and PCC.nH>0
PCC.beta=1/(PCC.k*PCC.T);PCC.vD=math.sqrt(2*PCC.k*PCC.T/PCC.M)
PCC.dnu=PCC.nu_int*PCC.vD/PCC.c
PCC.theta=PCC.k*PCC.T/(PCC.M*PCC.c**2);PCC.zeta=1/PCC.theta
PCC.scaledK2=float(kve(2,PCC.zeta))
if not np.isfinite(PCC.scaledK2) or PCC.scaledK2<=0:
    z=PCC.zeta;PCC.scaledK2=math.sqrt(math.pi/(2*z))*(1+15/(8*z)+105/(128*z*z)-945/(3072*z**3))
PCC.const_exact=PCC.nH*PCC.c*PCC.sigT*PCC.area_int*PCC.h*PCC.dnu/(PCC.M*PCC.c**2)
PCC.const_base=PCC.nH*PCC.c*PCC.sigT*PCC.area_abs*PCC.h*PCC.dnu/(PCC.M*PCC.c**2)
assert EX.PCC is PCC and SC.PCC is PCC
"""+a)
 a=s.index("for n in levels:\n    Q=np.concatenate")
 s=s[:a]+"""# Preserve exact integrated angular moments, not every quadrature-node array.
out=dict(pairs=base['pairs'],bounds=base['bounds'],nu0=base['nu0'],dnu=base['dnu'],z0=z0,temperature=PCC.T,neutral=PCC.nH)
for n in levels:
    out[f'Q{n}']=np.array([np.einsum('a,aij->ij',r[3],r[4][n]) for r in rows])
out['P8']=np.array([np.einsum('a,al,aij->lij',r[3],legvander(r[2],6),r[4][8]) for r in rows])
out['direct']=np.array([r[6] for r in rows]);out['gross']=np.array([r[7] for r in rows])
np.savez_compressed(root/'INTEGRATED.npz',**out)
result=dict(T=PCC.T,nHI=PCC.nH,dnu=PCC.dnu,z0=z0,pairs=len(rows),samples=int(off[-1]),levels=levels,max_marginal=max(r[8] for r in rows),max_same_sym=max(r[9] for r in rows),direct=out['direct'].sum(0).tolist(),gross=out['gross'].sum(0).tolist(),elapsed=time.monotonic()-start,sha=sha(root/'INTEGRATED.npz'))
(root/'SOURCE_RESULTS.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\\n');print(result,flush=True)
"""
 gen=D/'compiler.py';gen.write_text(s)
 sys.path.insert(0,str(R/'research/r118c4w_constraint_h'));from finite_h import context
 c=context(128);p=R/'research/r118c4y_physical_owner/physical_updated.npz';z=np.load(p)
 states=[dict(name='reference',T=3000.,nHI=250e6,Tr=3000.,index=None)]
 for i in [0,886,1773]:
  u=float(z['u'][i]);x,T=z['y'][i]*[1,3000];_,nh=c.model.cosmology(np.expm1(-u));states.append(dict(name='state'+str(i),index=i,u=u,x=float(x),T=float(T),nHI=float(nh*(1-x)),Tr=float(c.model.tcmb0_K*np.exp(-u))))
 sources={str(q.relative_to(R)):sha(q) for q in [R/'data/full_scalar_com_khw_v050.npz',*[R/'src/full_bianchi_hyrec/recoil'/f for f in ['pair_cell_conductance.py','exterior_interface.py','same_cell_regular.py','scalar_com_khw.py','nonlinear_bose_runtime.py']]]}
 binding=dict(prior_compiler=sha(src),generated_compiler=sha(gen),history_sha=sha(p),sources=sources,states=states,scope='actual source T and neutral H density, same original fixed dimensionless support and quadrature; no physical excited-state re-fit')
 (D/'SOURCE_BINDING.json').write_text(json.dumps(binding,indent=2)+'\n')
 env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
 for v in states:
  out=D/v['name'];cmd=[sys.executable,str(gen),'--rec',str(R),'--out',str(out),'--workers','4','--temperature',repr(v['T']),'--neutral',repr(v['nHI'])]
  with (D/(v['name']+'.log')).open('w') as f:r=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=240)
  assert r.returncode==0,(v,r.returncode);print('source',v['name'],json.loads((out/'SOURCE_RESULTS.json').read_text())['elapsed'],flush=True)
 ref=np.load(D/'reference/INTEGRATED.npz');prior=np.load(Y/'INTEGRATED_SOURCE.npz');assert np.array_equal(ref['pairs'],prior['pairs']) and np.array_equal(ref['bounds'],prior['bounds'])
 rows=[]
 for v in states:
  q=np.load(D/v['name']/'INTEGRATED.npz');j=json.loads((D/v['name']/'SOURCE_RESULTS.json').read_text())
  assert q['pairs'].shape==(459,2) and j['samples']==73304 and j['max_marginal']<1e-10
  assert np.all(q['Q8']>=0) and np.max(abs(q['P8'][:,0]-q['Q8']))/np.max(q['Q8'])<1e-13
  errors={};factor=v['nHI']/250e6
  for n in [1,2,4,8]:
   k='Q'+str(n);r=ref[k];x=q[k];errors[k]=dict(relative_raw_density_only=float(np.linalg.norm(x-factor*r)/np.linalg.norm(x)),relative_normalized_density_only=float(np.linalg.norm(x/float(q['z0'])-factor*r/float(ref['z0']))/np.linalg.norm(x/float(q['z0']))),reference_relative=float(np.linalg.norm(r-prior[k])/np.linalg.norm(prior[k])))
   assert errors[k]['reference_relative']<1e-13
  rows.append(v|dict(compile=j,comparison=errors))
 (D/'CALIBRATION.json').write_text(json.dumps(dict(rows=rows,binding_sha=sha(D/'SOURCE_BINDING.json')),indent=2)+'\n')
 print('CALIBRATION COMPLETE',[(v['name'],v['comparison']['Q8']) for v in rows],flush=True)
if __name__=='__main__':main()
