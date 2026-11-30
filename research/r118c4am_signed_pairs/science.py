from pathlib import Path
import numpy as np,json,sys,math,hashlib
from scipy.constants import c,h,e
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4am_signed_pairs','REC':H/'Downloads/htt_r109_original_rec/research/r118c4am_cross_measure','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4am_event_clock'}
def load(p):return json.loads(p.read_text())
def sha(p):
 d=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):d.update(b)
 return d.hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def fmax(x):return float(np.max(np.abs(x)))
def bass():
 q=roots['BASS'];p=q.parent/'r118c4ak_angular_goal';prior=q.parent/'r118c4al_adjoint_frequency';j=load(q/'PARENT_DUAL.json')
 assert j['raw_sha']==sha(q/'PARENT_DUAL.npz') and j['mixed_sha']==sha(q/'signed/LIFTED.npz') and len(j['rows'])==6
 assert all(x['exit']==0 for x in load(q/'COMPILE.json')+load(q/'WEIGHT_RUNS.json')+load(q/'RUNS.json'))
 rows=[];z=np.load(q/'PARENT_DUAL.npz')
 for n in [8,16]:
  rs=[r for r in j['rows'] if r['n']==n];assert len(rs)==3
  w=np.load(q/f'WEIGHT_{n}.npz');old=np.load(prior/f'DUAL_{n}.npz');assert np.array_equal(w['signed'],old['signed'])
  W=w['W'];ii=w['edge_i'];jj=w['edge_j'];N=len(w['x']);actual_pred=0.;coarse_sum=0.;selected_sum=0.;max_parent=0.
  for r in rs:
   name=r['state'];eta=z[f'{name}_{n}_eta'];sel=r['selected'];assert len(set(sel))==32
   a,b=[np.load(q/l/name/'EVENT.npz') for l in ['angular','joint']]
   k=int(np.flatnonzero(w['state_names']==name)[0]);den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
   S0,S1=[v[f'S{n}'] for v in [a,b]];mix=np.load(q/'signed'/name/'EVENT.npz');M=mix[f'S{n}'];actual_pred+=math.fsum(-(S1[ii,jj]-M[ii,jj])*W[k]/den)
   raw=math.fsum(-(S1[ii,jj]-S0[ii,jj])*W[k]/den);coarse_sum+=raw;selected_sum+=math.fsum(eta[sel]);max_parent=max(max_parent,abs(raw-math.fsum(eta)))
   assert abs(raw-math.fsum(eta))<1e-15
   assert np.array_equal(a['pairs'],b['pairs']) and np.array_equal(w['x'],mix[f'x{n}'])
   assert rel(M@mix[f'x{n}'],mix[f'E{n}'])<2e-9 and np.max(M-np.diag(M.diagonal()))<=0
  predicted=math.fsum(r['remaining_prediction'] for r in rs);assert abs(predicted-actual_pred)<1e-15 and abs(coarse_sum-math.fsum(w['signed'].ravel()))<1e-15
  vals={}
  for lane,path in [('coarse',p/'runs'/f'angular_{n}'),('fine',p/'runs'/f'joint_{n}'),('old_gross',prior/'runs'/f'adaptive_{n}'),('signed',q/'runs'/f'signed_{n}')]:
   m=load(path/'RESULT.json');r=m['rows'][0];a=np.load(path/'TRAJECTORY.npz');u=a[f'{n}_responsive_2_u'];l=a[f'{n}_responsive_2_ledger'];y=a[f'{n}_responsive_2_dy'];assert r['status']=='COMPLETE' and r['steps']==3546 and r['min_scaled_stock']>0 and fmax(l[:,4:6])<1e-5 and np.isfinite(y).all()
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-r['collision_eV_H'])<1e-19
   anchor={k:m[k] for k in ['source_sha','history_sha','geometry_sha','substeps','scale_photons_H']}
   if lane=='coarse':clock=u.copy();bind=anchor
   else:assert np.array_equal(clock,u) and anchor==bind
   vals[lane]=dict(recoil=r['collision_eV_H'],number=r['number_ledger_relative'],energy=r['energy_ledger_relative'],stock=r['min_scaled_stock'],seconds=r['seconds'],raw_sha=sha(path/'TRAJECTORY.npz'))
  c0,f0,m0=[vals[k]['recoil'] for k in ['coarse','fine','signed']]
  original=f0-c0;real=f0-m0
  rows.append(dict(n=n,lanes=vals,original_error=original,signed_remaining_error=real,residual_fraction=abs(real)/abs(original),old_gross_fraction=abs(f0-vals['old_gross']['recoil'])/abs(original),fixed_dual_predicted_remaining=actual_pred,linear_prediction_discrepancy=real-actual_pred,max_parent_closure=max_parent,full_signed_parent_sum=coarse_sum,selected_signed_sum=selected_sum,per_state=rs))
 put(q/'SCIENCE_AUDIT.json',dict(rows=rows,scope='same exact C4AK source and clock, actual mixed positive graph versus full coarse/fine histories; exact signed parent attribution, fixed-dual selection is not nonlinear guarantee; n16 heldout mesh, no online cost admission'))
def rec():
 q=roots['REC'];j={lane:load(q/f'CROSS_{lane}.json') for lane in ['coarse','fine']}
 assert all(r['exit']==0 for r in load(q/'RUNS.json')) and all(len(v['rows'])==4 for v in j.values())
 rows=[];raw_errors=[]
 for lane,v in j.items():
  assert v['raw_sha']==sha(q/f'CROSS_{lane}.npz')
  z=np.load(q/f'CROSS_{lane}.npz');fac=h*v['dnu']/e/v['nh']
  for r in v['rows']:
   for a in r['projection']:
    n=a['n'];tag=f"{r['side']}_{r['shell']}_{n}"
    C=z[tag+'_C'];x=z[tag+'_inside_x'];y=z[tag+'_outside_x'];ai=z[tag+'_inside_activity'];ao=z[tag+'_outside_activity'];di=z[tag+'_direct_in'];do=z[tag+'_direct_out'];assert np.min(C)>=0 and np.isfinite(C).all()
    F=C*(ao[None,:]-ai[:,None]);ni=math.fsum(di)/v['nh'];no=math.fsum(do)/v['nh'];ng=math.fsum(F.ravel())/v['nh']
    ed=fac*(math.fsum(x*di)+math.fsum(y*do));eg=fac*math.fsum(((x[:,None]-y[None,:])*F).ravel())
    scale=max(abs(a['energy_direct_eV_H_s']),abs(a['energy_graph_eV_H_s']),1e-300)
    assert abs(ed-a['energy_deposit_eV_H_s'])<1e-10*scale and abs(eg-a['energy_graph_eV_H_s'])<1e-10*scale
    assert abs(ni-a['number_direct_per_H_s'])<1e-10*max(abs(ni),1e-300) and abs(ng-ni)<1e-10*max(abs(ni),1e-300)
    raw_errors.append(dict(lane=lane,side=r['side'],shell=r['shell'],n=n,number_balance=abs(ni+no),graph_energy_replay=abs(eg-a['energy_graph_eV_H_s']),direct_energy_replay=abs(ed-a['energy_direct_eV_H_s'])))
 for r in j['fine']['rows']:
  a=next(s for s in j['coarse']['rows'] if (s['side'],s['shell'])==(r['side'],r['shell']))
  assert a['interval']==r['interval'] and a['native_index_original']==r['native_index_original']
  row=dict(side=r['side'],shell=r['shell'],interval=r['interval'],native_center=r['native_center'],number_per_H_s=r['number_per_H_s'],energy_eV_H_s=r['energy_eV_H_s'],gross_energy_eV_H_s=r['gross_energy_eV_H_s'],mass_relative_order_change=abs(r['mass_density_per_s']-a['mass_density_per_s'])/max(r['mass_density_per_s'],1e-300),number_relative_order_change=abs(r['number_per_H_s']-a['number_per_H_s'])/max(r['gross_number_per_H_s'],1e-300),energy_relative_order_change=abs(r['energy_eV_H_s']-a['energy_eV_H_s'])/max(r['gross_energy_eV_H_s'],1e-300),projection=r['projection'])
  es=[z['energy_projection_gross_relative'] for z in r['projection']]
  row['projection_error_ratios']=[es[0]/max(es[1],1e-300),es[1]/max(es[2],1e-300)]
  rows.append(row)
 sums={}
 for name in ['red','blue','both']:
  rr=[v for v in rows if name=='both' or v['side']==name];first=[v for v in rr if v['shell']==1];second=[v for v in rr if v['shell']==2]
  sums[name]=dict(number_per_H_s=math.fsum(v['number_per_H_s'] for v in rr),energy_eV_H_s=math.fsum(v['energy_eV_H_s'] for v in rr),shell2_fraction_gross=math.fsum(v['gross_energy_eV_H_s'] for v in second)/max(math.fsum(v['gross_energy_eV_H_s'] for v in first+second),1e-300))
 put(q/'SCIENCE_AUDIT.json',dict(scope='physical finite cross measure at actual native snapshot, dilute interpolation. Exact direct deposition moment; positive graph projection differs by within-hat covariance. Shell2 is finite domain sensitivity not omitted-tail bound. No live REC closure or native virtual stock identity.',rows=rows,sums=sums,reciprocity={k:{'max':v['raw_swap_max_sample_relative'],'gross':v['raw_swap_gross_relative']} for k,v in j.items()},raw_checks=raw_errors))
def rei():
 q=roots['REI'];j=load(q/'EVENT_CLOCK.json');k=load(q/'THREE_LEVEL.json')
 assert j['raw_sha']==sha(q/'EVENT_CLOCK.npz') and k['raw_sha']==sha(q/'THREE_LEVEL.npz')
 assert sum(v['counts']['PASS'] for v in j['gates'].values())==393222 and all(all(x==0 for x in v.values()) for v in j['joins'].values())
 z=np.load(q/'EVENT_CLOCK.npz');assert np.all(np.diff(z['T2_tau'])>0)
 assert fmax(z['decomp_total']-z['decomp_same_exposure']-z['decomp_exposure_shift'])<1e-16
 raw=np.load(q/'THREE_LEVEL.npz')
 for m,v in k['rows'].items():
  assert len(raw[m+'_indices'])==v['samples']>1
  for f,r in v['observables'].items():
   d=[raw[f'{m}_{f}_T{i}_PLUS']-raw[f'{m}_{f}_T{i}_ZERO'] for i in range(3)]
   assert np.array_equal(d[1]-d[0],raw[f'{m}_{f}_D01_pair']) and np.array_equal(d[2]-d[1],raw[f'{m}_{f}_D12_pair'])
 put(q/'SCIENCE_AUDIT.json',dict(scope='independent raw algebra, original source floors and exact T1 archived segment continuation, three-level sampled common coordinate only; no continuum convergence order',event_clock_sha=sha(q/'EVENT_CLOCK.json'),three_level_sha=sha(q/'THREE_LEVEL.json'),sample_counts={m:v['samples'] for m,v in k['rows'].items()},gate_rows=393222,clock_identity_max=fmax(z['decomp_total']-z['decomp_same_exposure']-z['decomp_exposure_shift'])))
if __name__=='__main__':{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
