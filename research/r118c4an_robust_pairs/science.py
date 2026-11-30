from pathlib import Path
import numpy as np,json,sys,math,hashlib
from scipy.constants import c,h,e
from scipy.stats import spearmanr
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4an_robust_pairs','REC':H/'Downloads/htt_r109_original_rec/research/r118c4an_cross_coupling','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4an_native_event'}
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
 q=roots['BASS'];p=q.parent/'r118c4am_signed_pairs';ref=q.parent/'r118c4ak_angular_goal'
 sys.path.insert(0,str(q));from robust import solve,proxy_features,upper
 j=load(q/'ROBUST.json');z=dict(np.load(q/'ROBUST.npz'));assert j['raw_sha']==sha(q/'ROBUST.npz') and j['mixed_sha']==sha(q/'robust/LIFTED.npz')
 assert all(v['exit']==0 for v in load(q/'WEIGHT_RUNS.json')+load(q/'RUNS.json')) and load(q/'ASSEMBLE_RUN.json')['exit']==0
 names=[r['state'] for r in j['rows']];rows=[];vectors={};features={};labels={}
 for n in [8,16]:
  w=np.load(q/f'WEIGHT_{n}.npz');wm=load(q/f'WEIGHT_{n}.json');assert wm['raw_sha']==sha(q/f'WEIGHT_{n}.npz') and wm['steps']==3546
  ii,jj=w['edge_i'],w['edge_j'];N=len(w['x']);pred=0.;closure=0.
  for r in j['rows']:
   name=r['state'];a,b=[dict(np.load(p/l/name/'EVENT.npz')) for l in ['angular','joint']];sel=r['selected'];assert len(set(sel))==32;M=dict(np.load(q/'robust'/name/'EVENT.npz'));assert np.array_equal(M['pairs'],a['pairs'])
   A=M[f'S{n}'];assert np.max(A-np.diag(A.diagonal()))<=0 and rel(A,A.T)<1e-13 and rel(w['x']@A,M[f'E{n}'])<2e-9
   assert fmax(A.sum(0))<1e-12*fmax(A)
   k=int(np.flatnonzero(w['state_names']==name)[0]);den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral']);v=-(b[f'S{n}'][ii,jj]-A[ii,jj])*w['W'][k]/den
   got=math.fsum(v);u=z[f'{name}_{n}_eta_updated'];prior=z[f'{name}_{n}_eta_prior'];expect=math.fsum(u[i] for i in range(459) if i not in set(sel));closure=max(closure,abs(got-expect));assert abs(got-expect)<1e-15;pred+=got
   # Independently rebuild selected off-diagonal sums directly from each stored parent.
   flat=np.zeros(N*N);sd=set(sel)
   for i in range(459):
    idx,val=upper(b if i in sd else a,n,i);flat[idx]+=val
   assert np.array_equal(flat.reshape(N,N)[ii,jj],-A[ii,jj])
   coarse=z[f'{name}_{n}_coarse_contraction'];features[name,n]=proxy_features(a,n,coarse);labels[name,n]=u
   vectors[name,n]=[v0/max(abs(math.fsum(v0)),1e-3*math.fsum(abs(v0)),1e-300) for v0 in [prior,u]]
  vals={}
  for name,folder in [('coarse',ref/'runs'/f'angular_{n}'),('fine',ref/'runs'/f'joint_{n}'),('signed',p/'runs'/f'signed_{n}'),('robust',q/'runs'/f'robust_{n}')]:
   m=load(folder/'RESULT.json');r=m['rows'][0];a=np.load(folder/'TRAJECTORY.npz');u=a[f'{n}_responsive_2_u'];l=a[f'{n}_responsive_2_ledger'];y=a[f'{n}_responsive_2_dy'];assert r['status']=='COMPLETE' and r['steps']==3546 and r['min_scaled_stock']>0 and fmax(l[:,4:6])<1e-5 and np.isfinite(y).all()
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-r['collision_eV_H'])<1e-19
   ident={k:m[k] for k in ['source_sha','geometry_sha','history_sha','substeps','scale_photons_H']}
   if name=='coarse':anchor=ident;clock=u.copy()
   else:assert ident==anchor and np.array_equal(u,clock)
   vals[name]=dict(recoil=r['collision_eV_H'],number=r['number_ledger_relative'],energy=r['energy_ledger_relative'],stock=r['min_scaled_stock'],seconds=r['seconds'],raw_sha=sha(folder/'TRAJECTORY.npz'))
  c0,f0,m0,r0=[vals[k]['recoil'] for k in ['coarse','fine','signed','robust']]
  rows.append(dict(n=n,lanes=vals,coarse_error=f0-c0,prior_error=f0-m0,new_error=f0-r0,prior_fraction=abs(f0-m0)/abs(f0-c0),new_fraction=abs(f0-r0)/abs(f0-c0),fixed_updated_dual_prediction=pred,prediction_discrepancy=(f0-r0)-pred,max_parent_replay_defect=closure,updated_previous_adjoint_defect=wm['absolute_defect']))
 # Purely coarse data proxy vs oracle-assisted reference-dual features.
 # Fine labels used exclusively for training on other states and evaluation.
 proxies=[];transfers=[]
 for n in [8,16]:
  for name in names:
   train=[s for s in names if s!=name];truth=abs(labels[name,n]);top=np.argsort(-truth,kind='stable')[:32]
   for lane,idx in [('pure_coarse_mass_m2_geometry',[0,1,2,5,6]),('reference_dual_assisted',list(range(7)))]:
    X=np.vstack([features[s,n][:,idx] for s in train]);y=np.concatenate([np.log10(np.maximum(abs(labels[s,n])/max(np.max(abs(labels[s,n])),1e-300),1e-70)) for s in train])
    coef=np.linalg.solve(X.T@X+np.eye(X.shape[1])*.1,X.T@y);pred=features[name,n][:,idx]@coef;rank=np.argsort(-pred,kind='stable')[:32]
    proxies.append(dict(n=n,holdout=name,lane=lane,spearman=float(spearmanr(pred,truth).statistic),top32_overlap=len(set(rank)&set(top)),gross_capture=float(truth[rank].sum()/truth.sum()),oracle_gross_capture=float(truth[top].sum()/truth.sum())))
 for name in names:
  train=[s for s in names if s!=name];V=np.vstack([vectors[s,n] for s in train for n in [8,16]]);ids,d=solve(V,32)
  test=np.vstack([vectors[name,n] for n in [8,16]]);r0=test.sum(1);r1=r0-test[:,ids].sum(1)
  transfers.append(dict(holdout=name,train=train,selected=ids.tolist(),train_worst=d['final'],holdout_before=r0.tolist(),holdout_after=r1.tolist(),holdout_worst_before=float(np.max(abs(r0))),holdout_worst_after=float(np.max(abs(r1)))))
 put(q/'SCIENCE_AUDIT.json',dict(scope='full 3546-step robust mixed histories on both fitted meshes; no heldout mesh. Updated prior mixed primal reference-dual weights, independent raw parent replay. Pure-coarse proxy and reference-dual-assisted proxy tested separately on calibration state holdouts; no new independent physical state, no online equal-error speed claim.',rows=rows,proxy=proxies,transfer=transfers,selection=j['rows']))
def rec():
 q=roots['REC'];p=q.parent/'r118c4am_cross_measure';j=load(q/'COUPLING_fine.json');old=load(p/'CROSS_fine.json');assert j['raw_sha']==sha(q/'COUPLING_fine.npz') and old['raw_sha']==sha(p/'CROSS_fine.npz') and j['panels']==old['panels']==1648
 z=np.load(q/'COUPLING_fine.npz');a=np.load(p/'CROSS_fine.npz');fac=h*j['dnu']/e/j['nh'];rows=[]
 for r in j['rows']:
  v=next(x for x in old['rows'] if x['side']==r['side'] and x['shell']==r['shell']);assert r['interval']==v['interval']
  for t in r['projection']:
   n=t['n'];tag=f"{r['side']}_{r['shell']}_{n}";C=z[tag+'_C'];assert np.array_equal(C,a[tag+'_C'])
   x=z[tag+'_inside_x'];y=z[tag+'_outside_x'];ai=z[tag+'_inside_activity'];ao=z[tag+'_outside_activity'];dc=z[tag+'_direct_coeff'];act=np.r_[ai,ao];target=fac*float(dc@act)
   assert abs(target-t['energy_direct_eV_H_s'])<1e-9*max(abs(target),1e-300)
   d=x[:,None]-y[None,:];rows0={}
   for lane in ['clip','min','max','global']:
    Q=z[tag+'_'+lane];F=Q*(ao[None,:]-ai[:,None]);assert Q.min()>=0
    N=math.fsum(F.ravel())/j['nh'];E=math.fsum((d*F).ravel())*fac;cv=np.r_[-np.sum(d*Q,axis=1),np.sum(d*Q,axis=0)]
    # detailed balance and row/column identity for arbitrary activity
    m=max(np.sum(abs(Q.sum(0)-C.sum(0))),np.sum(abs(Q.sum(1)-C.sum(1))))/C.sum();assert m<1e-12
    assert abs(N-t['number_direct_per_H_s'])<1e-9*max(abs(N),1e-300)
    assert abs(E-t['coupling'][lane]['energy_eV_H_s'])<1e-10*max(abs(E),abs(target),1e-300)
    assert abs(fac*float(cv@act)-E)<1e-9*max(abs(E),1e-300)
    rows0[lane]=dict(energy=E,number=N,relative_marginal=float(m),coefficient_defect=rel(cv,dc),energy_defect=E-target)
   L=z[tag+'_min'];U=z[tag+'_max'];lam=t['global_mix'];assert np.array_equal(z[tag+'_global'],(1-lam)*L+lam*U)
   rows.append(dict(side=r['side'],shell=r['shell'],n=n,product_reproduced=True,target=target,old_product_gross_relative=t['energy_projection_gross_relative'],global_gross_relative=t['coupling']['global']['error_gross_relative'],clip_gross_relative=t['coupling']['clip']['error_gross_relative'],feasible=t['shell_global_feasible'],local_feasible_mass=t['eventwise_feasible_mass_fraction'],global_mix=lam,minimum=t['minimum_energy_eV_H_s'],maximum=t['maximum_energy_eV_H_s'],product_coeff_defect=t['product_all_activity_coeff_relative'],alternatives=rows0))
 put(q/'SCIENCE_AUDIT.json',dict(scope='actual C4AM fine 1648 panels, 12 shell/mesh cases and four alternatives each, exact old product graph replay. Positive graph fixed marginal conservation; state-specific energy interval and all-activity coefficient defect. No live coupled evolution.',rows=rows,feasible_count=sum(r['feasible'] for r in rows),source_sha=sha(q/'COUPLING_fine.json')))
def rei():
 q=roots['REI'];j=load(q/'NATIVE_CLOCK.json');t=load(q/'THREE_LEVEL.json');r=load(q/'RUN.json');assert j['raw_sha']==sha(q/'NATIVE_CLOCK.npz') and t['raw_sha']==sha(q/'THREE_LEVEL.npz')
 count=sum(3*(v['summary']['delta_counts']['accepted']+1) for v in r['rows']);assert count==sum(v['counts']['PASS'] for v in j['gates'].values()) and all(all(x==0 for x in v.values()) for v in j['joins'].values())
 z=np.load(q/'NATIVE_CLOCK.npz');a=np.load(q/'THREE_LEVEL.npz')
 for label in ['combined','new_anchor']:
  assert np.all(np.diff(z[label+'_event'])>0)
  assert fmax(z[label+'_total']-z[label+'_same_event']-z[label+'_event_shift'])<1e-16
 for m,v in t['rows'].items():
  assert len(a[m+'_indices'])==v['samples']>1
  for k in v['observables']:
   d=[a[f'{m}_{k}_T{i}_PLUS']-a[f'{m}_{k}_T{i}_ZERO'] for i in range(3)]
   assert np.array_equal(d[1]-d[0],a[f'{m}_{k}_D01_pair']) and np.array_equal(d[2]-d[1],a[f'{m}_{k}_D12_pair'])
 put(q/'SCIENCE_AUDIT.json',dict(scope='actual T2 native event and exact prior join, original-grid T0/T1/T2 all seven observables; no continuum convergence order',gate_rows=count,sample_counts={k:v['samples'] for k,v in t['rows'].items()},native_clock_sha=sha(q/'NATIVE_CLOCK.json'),three_level_sha=sha(q/'THREE_LEVEL.json')))
if __name__=='__main__':{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
