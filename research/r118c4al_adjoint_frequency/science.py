from pathlib import Path
import numpy as np,json,sys,math,hashlib
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4al_adjoint_frequency','REC':H/'Downloads/htt_r109_original_rec/research/r118c4al_geometric_owner','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4al_relational_clock'}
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
 q=roots['BASS'];p=q.parent/'r118c4ak_angular_goal';states=load(q/'SELECTION.json')['pairs']
 assert len(states)==3 and all(len(v)==32 for v in states.values())
 assert load(q/'SELECTION.json')['source']==sha(q/'DUAL_8.json')
 duals=load(q/'DUAL_RUNS.json');compile=load(q/'COMPILE.json');runs=load(q/'RUNS.json')
 assert len(duals)==2 and len(compile)==3 and len(runs)==2 and all(x['exit']==0 for x in duals+compile+runs)
 rows=[];graphs=[]
 for n in [8,16]:
  dual=load(q/f'DUAL_{n}.json');f=q/f'DUAL_{n}.npz';z=np.load(f);assert dual['raw_sha']==sha(f)
  led=z['ledger'];assert led.shape==(3546,9) and np.isfinite(led).all()
  sums=[math.fsum(led[:,i]) for i in range(9)]
  recon=sums[0]+sums[1]+sums[2]-sums[4];act=sums[3];err=abs(recon-act);assert err<max(1e-15,1e-5*abs(act))
  assert abs(math.fsum(z['signed'].ravel())-sums[0])<1e-15
  assert abs(dual['actual_delta']-act)<1e-20
  rr={}
  clock=None
  for lane,path in [('coarse',p/'runs'/f'angular_{n}'),('fine',p/'runs'/f'joint_{n}'),('adaptive',q/'runs'/f'adaptive_{n}')]:
   m=load(path/'RESULT.json');a=m['rows'][0];raw=np.load(path/'TRAJECTORY.npz');l=raw[f'{n}_responsive_2_ledger'];u=raw[f'{n}_responsive_2_u'];y=raw[f'{n}_responsive_2_dy'];assert a['status']=='COMPLETE' and a['steps']==3546 and a['min_scaled_stock']>0
   assert np.all(np.isfinite(y)) and fmax(l[:,4:6])<1e-5 and len(u)==3547
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-a['collision_eV_H'])<1e-19
   keys=['source_sha','history_sha','geometry_sha','substeps','scale_photons_H']
   if clock is None:clock=u;anchor={k:m[k] for k in keys}
   else:assert np.array_equal(u,clock) and all(anchor[k]==m[k] for k in keys)
   rr[lane]=dict(recoil=a['collision_eV_H'],steps=a['steps'],stock=a['min_scaled_stock'],number=a['number_ledger_relative'],energy=a['energy_ledger_relative'],raw_sha=sha(path/'TRAJECTORY.npz'),seconds=a['seconds'])
  c,j,a=[rr[k]['recoil'] for k in ['coarse','fine','adaptive']]
  ratio=abs(a-j)/abs(c-j);state_rows=[]
  for state in states:
   fs=[p/'angular'/state/'EVENT.npz',p/'joint'/state/'EVENT.npz',q/'adaptive'/state/'EVENT.npz'];arr=[np.load(f0) for f0 in fs];x=arr[0][f'x{n}'];mats=[a0[f'S{n}'] for a0 in arr]
   for a0,M in zip(arr,mats):
    assert np.array_equal(a0['pairs'],arr[0]['pairs']) and np.array_equal(a0[f'x{n}'],x)
    assert rel(M,M.T)<1e-13
    off=M.copy();np.fill_diagonal(off,0);assert off.max()<=0
    assert fmax(M.sum(0))<1e-12*max(fmax(M),1e-300)
    assert rel(M@x,a0[f'E{n}'])<1e-8
   assert int(arr[2]['selected_count'])==32
   pairs=arr[0]['pairs'];sel={tuple(v) for v in states[state]};is_sel=np.array([tuple(v) in sel for v in pairs])
   # Pair-wise direct evidence: selected pair masses match fine; all others match coarse.
   for key in ['mass','m2']:
    target=np.where(is_sel,arr[1][key],arr[0][key]);assert np.array_equal(arr[2][key],target),(n,state,key,rel(arr[2][key],target))
   state_rows.append(dict(state=state,selected_count=int(is_sel.sum()),graph_relative_coarse_fine=rel(mats[0],mats[1]),graph_relative_adaptive_fine=rel(mats[2],mats[1]),selected_fine_mass_exact=True,raw=[sha(f0) for f0 in fs]))
  selection_overlap={state:len({tuple(v) for v in states[state]} & {tuple(v) for v in dual['ranks'][state]['selected']}) for state in states}
  rows.append(dict(n=n,actual=act,predicted=sums[0],primal_roundoff=sums[1],dual_roundoff=sums[2],goal_ledger_delta=sums[4],reconstructed=recon,defect=err,cancellation_ratio=abs(sums[0])/sums[5],gross=sums[5],lanes=rr,residual_fraction=ratio,error_reduction=1-ratio,selection_overlap=selection_overlap,local_ranking_overlap={k:v['overlap'] for k,v in dual['ranks'].items()},graph=state_rows))
 put(q/'SCIENCE_AUDIT.json',dict(scope='actual 32 native pairs of 459 per state selectively frequency lifted; selection trained from n8 using pre-existing full reference; n16 grid held out; no certified speed or continuum error; signed finite dual includes realized residuals',rows=rows,compile_seconds={x['name']:x['seconds'] for x in compile}))
def rec():
 q=roots['REC'];p=q.parent/'r118c4aj_return_center';runs=load(q/'RUNS.json');smoke=load(q/'SMOKE.json')
 assert len(runs)==len(smoke)==3 and all(x['exit']==0 for x in runs+smoke)
 rows={}
 for r in runs:
  kind,n,N=r['kind'],r['n'],r['N'];tag=f'{kind}_{n}';f=q/f'center_match_geo_{kind}_{n}_{N}_fixed_s1.npz';m=load(f.with_suffix('.json'));z=np.load(f);u=z['u'];dt=np.diff(u);l=z['ledger'];ow=z['ownership'];sup=z['support'];ct=z['center']
  assert m['status']=='COMPLETE' and N==m['steps']==1773 and ow.shape==(N,4,6) and sup.shape==(N,3,3)
  assert np.all(dt>0) and np.isfinite(ow).all() and np.isfinite(sup).all()
  assert m['code_sha']==sha(q/'center.py') and m['min_scaled_stock']>0 and m['min_positive']>0 and fmax(l[:,4:6])<1e-5
  assert fmax(np.diff(z['gas_x'])-dt*l[:,6])<1e-13 and abs(math.fsum(l[:,0])*m['scale_photons_H']-m['recoil_eV_H'])<1e-19
  # Actual support partition, same native geometric owner for all accepted physical stages.
  counts=np.unique(sup[:,:,0]);mismatches=int(np.count_nonzero(sup[:,:,1]));assert np.array_equal(counts,[9]) and mismatches==0
  assert fmax(ow[:,:,5])<3e-10
  assert fmax(ow[:,0,3])==0 and fmax(ow[:,3,3])==0
  sums=np.einsum('i,ijk->jk',dt,ow)
  sm=np.load(q/f'center_match_geo_{kind}_{n}_16_fixed_s1.npz');prefix={key:fmax(sm[key]-z[key][:len(sm[key])]) for key in ['u','gas_x','gas_T','dy','source','ownership','support']}
  assert all(v==0 for v in prefix.values()),(tag,prefix)
  entry=dict(recoil=m['recoil_eV_H'],direct_recoil=m['direct_recoil_eV_H'],final_x=m['final_x'],final_T=m['final_T_K'],steps=N,raw_sha=sha(f),min_stock=m['min_scaled_stock'],root=m['root_defect'],matrix=m['matrix_residual'],number=m['number_ledger'],energy=m['energy_ledger'],support_nodes=counts.tolist(),geometric_outer_mismatches=mismatches,stages=int(N*3),max_lte_relative=fmax(ow[:,:,5]),edge_count_ranges=[[float(ow[:,i,0].min()/3),float(ow[:,i,0].max()/3)] for i in range(4)],integrated_owner=sums.tolist(),group_columns=['edge_count_sum','signed_native_energy_eV_H','gross_native_energy_eV_H','signed_interior_number_per_H','gross_edge_number_per_H','LTE_defect_sum'],groups=['removed_internal','retained_red_cross','retained_blue_cross','retained_exterior'],prefix=prefix)
  if kind=='event':
   prev=np.load(p/'center_match_outer_8_1773_fixed_s1.npz')
   parity={k:fmax(z[k]-prev[k]) for k in ['u','gas_x','gas_T','dy','source','ledger','center','interface','last']}
   assert all(v==0 for v in parity.values()),parity
   entry['prior_outer_parity']=parity
  rows[tag]=entry
 a=rows['event_8'];b=rows['event_joint_8'];c=rows['event_joint_16']
 compare={k:dict(joint8_minus_old8=b[k]-a[k],joint16_minus_joint8=c[k]-b[k]) for k in ['recoil','final_x','final_T']}
 put(q/'SCIENCE_AUDIT.json',dict(scope='actual geometric point-bin ownership and full fixed-T source evolution; internal native energy is counterfactual removed channel; virtual-level coordinate moments not identified with physical gas deposition; no autonomous thermal closure',rows=rows,comparison=compare))
def main():{'BASS':bass,'REC':rec}[sys.argv[1]]()
if __name__=='__main__':main()
