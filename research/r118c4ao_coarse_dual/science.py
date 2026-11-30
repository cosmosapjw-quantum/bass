from pathlib import Path
import numpy as np,json,sys,math,hashlib
from scipy.constants import c,h,e
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4ao_coarse_dual','REC':H/'Downloads/htt_r109_original_rec/research/r118c4ao_event_nodes','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4ao_stage_event'}
def load(p):return json.loads(p.read_text())
def sha(p):
 d=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):d.update(b)
 return d.hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def fmax(x):return float(np.max(np.abs(x)))
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def bass():
 q=roots['BASS'];p=q.parent/'r118c4am_signed_pairs';p1=q.parent/'r118c4an_robust_pairs';ref=q.parent/'r118c4ak_angular_goal'
 j=load(q/'VALIDATION.json');s=load(q/'SELECTION.json');assert j['selection_sha']==sha(q/'SELECTION.json') and j['raw_sha']==sha(q/'FINE_CHECK.npz') and s['raw_sha']==sha(q/'PILOT_ETA.npz')
 assert all(v['exit']==0 for v in load(q/'WEIGHT_RUNS.json')+load(q/'COMPILE_PILOT.json')+load(q/'RUNS.json'))
 assert load(q/'SELECT_RUN.json')['exit']==0 and load(q/'HOLDOUT_FINE_RUN.json')['exit']==0 and load(q/'VALIDATION_RUN.json')['exit']==0
 # Selection artifact timestamp relative to newly compiled fine state and input SHA.
 assert (q/'SELECTION.json').stat().st_mtime_ns<(q/'joint/state1329/EVENT.npz').stat().st_mtime_ns
 assert all(len(set(v['selected']))==32 for v in s['rows'])
 raw=dict(np.load(q/'FINE_CHECK.npz'));pilot=dict(np.load(q/'PILOT_ETA.npz'));rows=[];checked=[]
 for n in [8,16]:
  W=dict(np.load(q/f'WEIGHT_{n}.npz'));m=load(q/f'WEIGHT_{n}.json');assert m['raw_sha']==sha(q/f'WEIGHT_{n}.npz')==s['weights'][str(n)] and m['steps']==3546 and fmax(W['dual_relative'])<1e-12
  assert m['coarse_trajectory_sha']==sha(ref/'runs'/f'angular_{n}'/'TRAJECTORY.npz')
  ii,jj=W['edge_i'],W['edge_j'];N=len(W['x']);pred=0.
  for r in s['rows']:
   name=r['state'];root=q if name=='state1329' else p;co=root/'angular'/name/'EVENT.npz';fi=root/'joint'/name/'EVENT.npz';lo=q/'low'/name/'EVENT.npz';assert sha(co)==r['coarse_sha'] and sha(lo)==r['low_sha']
   a,b,l=[dict(np.load(f)) for f in [co,fi,lo]];mm=dict(np.load(q/'pilot'/name/'EVENT.npz'));assert np.array_equal(a['pairs'],b['pairs']) and np.array_equal(a['pairs'],l['pairs'])
   C=mm[f'S{n}'];assert np.max(C-np.diag(C.diagonal()))<=0 and rel(C,C.T)<1e-13 and rel(W['x']@C,mm[f'E{n}'])<2e-9
   assert fmax(C.sum(0))<1e-12*fmax(C)
   w=W['W_hold'] if name=='state1329' else W['W'][int(np.flatnonzero(W['state_names']==name)[0])]
   den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
   e0=math.fsum(-(a[f'S{n}'][ii,jj]-l[f'S{n}'][ii,jj])*w/den);e1=math.fsum(-(b[f'S{n}'][ii,jj]-a[f'S{n}'][ii,jj])*w/den);e2=math.fsum(-(b[f'S{n}'][ii,jj]-C[ii,jj])*w/den)
   u=pilot[f'{name}_{n}_pilot_eta'];v=raw[f'{name}_{n}_fine_eta'];ids=set(r['selected']);assert max(abs(e0-math.fsum(u)),abs(e1-math.fsum(v)),abs(e2-math.fsum(v[i] for i in range(len(v)) if i not in ids)))<1e-15
   # Verify selected off-diagonal sums directly from exact parent sparse blocks.
   flat=np.zeros(N*N)
   for i in range(len(v)):
    z=b if i in ids else a;ptr=z[f'ptr{n}'];sl=slice(ptr[i],ptr[i+1]);flat[z[f'edges{n}'][sl]]+=z[f'values{n}'][sl]
   assert np.array_equal(flat.reshape(N,N)[ii,jj],-C[ii,jj])
   checked.append(dict(state=name,n=n,low_to_coarse=e0,coarse_to_fine=e1,mixed_to_fine=e2,ratio=e2/max(abs(e1),1e-300)))
   if name!='state1329':pred+=e2
  vals={}
  for name,folder in [('coarse',ref/'runs'/f'angular_{n}'),('fine',ref/'runs'/f'joint_{n}'),('signed',p/'runs'/f'signed_{n}'),('robust',p1/'runs'/f'robust_{n}'),('pilot',q/'runs'/f'pilot_{n}')]:
   m=load(folder/'RESULT.json');r=m['rows'][0];a=np.load(folder/'TRAJECTORY.npz');u=a[f'{n}_responsive_2_u'];l=a[f'{n}_responsive_2_ledger'];y=a[f'{n}_responsive_2_dy'];assert r['status']=='COMPLETE' and r['steps']==3546 and r['min_scaled_stock']>0 and fmax(l[:,4:6])<1e-5 and np.isfinite(y).all()
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-r['collision_eV_H'])<1e-19
   ident={k:m[k] for k in ['source_sha','geometry_sha','history_sha','substeps','scale_photons_H']}
   if name=='coarse':anchor=ident;clock=u.copy()
   else:assert ident==anchor and np.array_equal(u,clock)
   vals[name]=dict(recoil=r['collision_eV_H'],number=r['number_ledger_relative'],energy=r['energy_ledger_relative'],stock=r['min_scaled_stock'],seconds=r['seconds'],raw_sha=sha(folder/'TRAJECTORY.npz'))
  c0,f0,m0,r0,s0=[vals[k]['recoil'] for k in ['coarse','fine','signed','robust','pilot']]
  rows.append(dict(n=n,lanes=vals,coarse_error=f0-c0,robust_error=f0-r0,pilot_error=f0-s0,robust_fraction=abs(f0-r0)/abs(f0-c0),pilot_fraction=abs(f0-s0)/abs(f0-c0),coarse_dual_directional_remaining=pred,prediction_discrepancy=f0-s0-pred))
 cost=j['holdout_cpu'];cost['hypothetical_pilot_plus_coarse_plus_selected_over_full_fine']=(cost['low_cpu']+cost['coarse_cpu']+cost['selected_fine_cpu'])/cost['full_fine_cpu']
 put(q/'SCIENCE_AUDIT.json',dict(rows=rows,coarse_dual_raw_parent_checks=checked,holdout=[r for r in j['rows'] if r['state']=='state1329'],all_proxy_rows=j['rows'],holdout_cpu=cost,scope='actual 3546-step three-calibration-state selected history; new state1329 kernels tested under local coarse-only adjoint direction; fine labels only after selection. Low and coarse are separate frequency rules not nested nodes. Worker CPU projection excludes dual and complete equal-error experiment; no certified online speed claim.'))
def rec():
 q=roots['REC'];p=q.parent/'r118c4am_cross_measure';a,b=[load(q/f'GRAPH_{l}.json') for l in ['coarse','fine']]
 for j in [a,b]:
  assert j['raw_sha']==sha(q/f"GRAPH_{j['lane']}.npz") and j['panels']==1860
  assert all(r['number_defect']<5e-12 and r['energy_balance_normalized']<1e-10 and r['min_photon_per_H']>0 for r in j['steps'])
  assert all(r['number_moment_max_relative']<2e-12 and r['centered_first_moment_max_absolute']<2e-10 for r in j['closures'])
 assert a['source_sha']==b['source_sha']==sha(q.parent/'r118c4ab_owner_decomposition/OWNERS.npz')
 rows=[]
 for x,y in zip(a['rows'],b['rows']):
  assert (x['side'],x['shell'],x['interval'])==(y['side'],y['shell'],y['interval'])
  rows.append(dict(side=x['side'],shell=x['shell'],coarse_energy=x['energy_eV_H_s'],fine_energy=y['energy_eV_H_s'],fine_number=y['number_per_H_s'],fine_gross=y['gross_energy_eV_H_s'],order_change_relative=abs(y['energy_eV_H_s']-x['energy_eV_H_s'])/max(y['gross_energy_eV_H_s'],1e-300),prior_fine_change_relative=y['relative_prior_energy_difference']))
 put(q/'SCIENCE_AUDIT.json',dict(rows=rows,coarse=a,fine=b,scope='independent raw graph replay after serializer error; physical quadrature-node stocks, positive frozen BE and matter energy ledger; bin 0/1 moments exact, flux approximation separately measured. One snapshot, no native owner or live temperature evolution.'))
def rei():
 q=roots['REI'];j=load(q/'EVENT_AUDIT.json');t=load(q/'THREE_LEVEL.json');r=load(q/'RUN.json');assert j['raw_sha']==sha(q/'EVENT_AUDIT.npz') and t['raw_sha']==sha(q/'THREE_LEVEL.npz')
 count=sum(3*(v['summary']['delta_counts']['accepted']+1) for v in r['rows']);assert count==sum(v['counts']['PASS'] for v in j['gates'].values()) and all(all(x==0 for y in v.values() for x in y.values()) for v in j['joins'].values())
 a=np.load(q/'THREE_LEVEL.npz')
 for m,v in t['rows'].items():
  assert len(a[m+'_indices'])==v['samples']>1
  for k in v['observables']:
   d=[a[f'{m}_{k}_T{i}_PLUS']-a[f'{m}_{k}_T{i}_ZERO'] for i in range(3)]
   assert np.array_equal(d[1]-d[0],a[f'{m}_{k}_D01_pair']) and np.array_equal(d[2]-d[1],a[f'{m}_{k}_D12_pair'])
 bd=load(q/'BOUNDARY_DIAGNOSTIC.json');diag=load(q/'DIAGNOSTIC.json');assert diag['source_files_checked']==126
 extra={}
 for case in ['ZERO','PLUS']:
  v=next(x for x in bd['rows'] if x['case']==case);p=q/(case+'_BOUNDARY.csv');assert v['sha']==sha(p)
  z=np.genfromtxt(p,delimiter=',',names=True,dtype=None,encoding='utf-8');s=np.genfromtxt(q/(case+'_STAGES.csv'),delimiter=',',names=True,dtype=None,encoding='utf-8');assert np.array_equal(z['accepted'],s['accepted']) and np.array_equal(z['half'],s['half']) and np.array_equal(z['dt'],s['dt'])
  assert np.array_equal(z['before'],s['density_only_rate']) and np.array_equal(z['end'],s['end_rate'])
  scale=math.fsum(s['event_increment']);d=z['dt'];bd0=math.fsum(d*z['boundary_rate']);in0=math.fsum(d*z['interior_rate']);err=math.fsum(d*(z['before']-z['end']))-bd0-in0
  assert abs(err)<1e-13*scale and fmax(z['reconstructed_end']-z['end'])<1e-13*fmax(z['end'])
  assert fmax(z['boundary_photons']-z['boundary_ledger_increment'])<1e-15 and np.array_equal(z['boundary_photons'],z['first_node_photons'])
  assert np.all(z['first_node_energy']==13.6)
  extra[case]=dict(relative_boundary_rate=bd0/scale,relative_interior_rate=in0/scale,closure=err,threshold_eV=float(z['first_node_energy'][0]),boundary_photons_sum=float(math.fsum(z['boundary_photons'])),max_boundary_ledger_diff=fmax(z['boundary_photons']-z['boundary_ledger_increment']),max_rate_reconstruction_relative=fmax(z['reconstructed_end']-z['end'])/fmax(z['end']),all_boundary_stock_from_first_node=True)
 put(q/'SCIENCE_AUDIT.json',dict(scope='exact native T2 continuation and three-level original sample comparison, actual chemical half-stage replay and geometry map threshold contribution from original source. Does not prove the continuum physical accuracy of threshold stock model.',gate_rows=count,sample_counts={k:v['samples'] for k,v in t['rows'].items()},event_audit_sha=sha(q/'EVENT_AUDIT.json'),three_level_sha=sha(q/'THREE_LEVEL.json'),diagnostic_source_identity=diag['source_binding_sha'],boundary=extra))
if __name__=='__main__':{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
