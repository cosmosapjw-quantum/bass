from pathlib import Path
import numpy as np,json,sys,math,hashlib
from scipy.constants import c,h,e
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4ap_nested_rule','REC':H/'Downloads/htt_r109_original_rec/research/r118c4ap_adaptive_moments','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4ap_threshold_remap'}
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
 q=roots['BASS'];p=q.parent/'r118c4am_signed_pairs';p1=q.parent/'r118c4ao_coarse_dual';ref=q.parent/'r118c4ak_angular_goal'
 j=load(q/'VALIDATION.json');s=load(q/'SELECTION.json');assert j['selection_sha']==sha(q/'SELECTION.json')
 assert s['lift_sha']==sha(q/'mixed/LIFTED.npz') and all(v['exit']==0 for v in load(q/'COMPILE.json')+load(q/'RUNS.json'))
 rows=[];checks=[]
 for n in [8,16]:
  W=dict(np.load(p1/f'WEIGHT_{n}.npz'));ii,jj=W['edge_i'],W['edge_j'];N=len(W['x']);pred=0.
  for r in s['rows']:
   name=r['state'];root=p1 if name=='state1329' else p;co=root/'angular'/name/'EVENT.npz';fi=root/'joint'/name/'EVENT.npz'
   z=q/'nested'/name/'NESTED.npz';m=q/'mixed'/name/'EVENT.npz';assert sha(co)==r['coarse_sha'] and sha(z)==r['nested_sha'] and sha(m)==r['mixed_sha']
   a,b,d,M=[dict(np.load(f)) for f in [co,fi,z,m]];ids=d['indices'];sel=set(r['selected']);assert len(ids)==len(set(ids))==64 and len(sel)==32 and sel<=set(ids)
   assert np.array_equal(a['pairs'][ids],d['pairs'])
   mat=M[f'S{n}'];assert np.max(mat-np.diag(mat.diagonal()))<=0 and rel(mat,mat.T)<1e-13 and rel(W['x']@mat,M[f'E{n}'])<2e-9
   assert fmax(mat.sum(0))<1e-12*fmax(mat)
   w=W['W_hold'] if name=='state1329' else W['W'][int(np.flatnonzero(W['state_names']==name)[0])]
   den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
   delta=math.fsum(-(b[f'S{n}'][ii,jj]-mat[ii,jj])*w/den)
   r0=next(v for v in j['rows'] if v['state']==name and v['n']==n);assert abs(delta-r0['actual_remaining'])<1e-15
   flat=np.zeros(N*N);mp={v:i for i,v in enumerate(ids)}
   for i in range(len(a['pairs'])):
    if i in sel:
     k=mp[i];idx,val=d[f'hi_{k}_{n}_edges'],d[f'hi_{k}_{n}_values']
    else:
     ptr=a[f'ptr{n}'];sl=slice(ptr[i],ptr[i+1]);idx,val=a[f'edges{n}'][sl],a[f'values{n}'][sl]
    flat[idx]+=val
   assert np.array_equal(flat.reshape(N,N)[ii,jj],-mat[ii,jj])
   work=d['work'];assert np.all(work[:,0]>work[:,1]) and np.all(work[:,1]>0)
   checks.append(dict(state=name,n=n,remaining=delta,graph_replayed=True,selected=len(sel),full_samples=int(work[:,0].sum()),shared_samples=int(work[:,1].sum())))
   if name!='state1329':pred+=delta
  vals={}
  for name,folder in [('coarse',ref/'runs'/f'angular_{n}'),('fine',ref/'runs'/f'joint_{n}'),('pilot',p1/'runs'/f'pilot_{n}'),('nested',q/'runs'/f'mixed_{n}')]:
   m=load(folder/'RESULT.json');r=m['rows'][0];a=np.load(folder/'TRAJECTORY.npz');u=a[f'{n}_responsive_2_u'];l=a[f'{n}_responsive_2_ledger'];y=a[f'{n}_responsive_2_dy']
   assert r['status']=='COMPLETE' and r['steps']==3546 and r['min_scaled_stock']>0 and fmax(l[:,4:6])<1e-5 and np.isfinite(y).all()
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-r['collision_eV_H'])<1e-19
   ident={k:m[k] for k in ['source_sha','geometry_sha','history_sha','substeps','scale_photons_H']}
   if name=='coarse':anchor=ident;clock=u.copy()
   else:assert ident==anchor and np.array_equal(u,clock)
   vals[name]=dict(recoil=r['collision_eV_H'],number=r['number_ledger_relative'],energy=r['energy_ledger_relative'],stock=r['min_scaled_stock'],seconds=r['seconds'],raw_sha=sha(folder/'TRAJECTORY.npz'))
  c0,f0,p0,m0=[vals[k]['recoil'] for k in ['coarse','fine','pilot','nested']]
  rows.append(dict(n=n,lanes=vals,coarse_error=f0-c0,pilot_fraction=abs(f0-p0)/abs(f0-c0),nested_error=f0-m0,nested_fraction=abs(f0-m0)/abs(f0-c0),directional_remaining=pred,prediction_discrepancy=f0-m0-pred))
 works=[r['work'] for r in s['rows']];tot=np.array(works).sum(0)
 put(q/'SCIENCE_AUDIT.json',dict(rows=rows,raw_parent_checks=checks,validation=j['rows'],work=dict(evaluations=int(tot[0]),reused=int(tot[1]),worker_cpu=float(tot[2]),density_cpu=float(tot[3]),avoided_fraction_vs_separate=float(tot[1]/(tot[0]+tot[1]))),scope='actual shared low/high frequency samples, 64-parent coarse-ranked pool and 32 selected nested high; actual three-state histories and local new-state conditional direction. Existing coarse kernels and dual reused; no equal-error full fresh cost benchmark.'))
def rec():
 q=roots['REC'];p=q.parent/'r118c4ao_event_nodes';j=load(q/'RESULT.json');part=load(q/'PARTITIONS.json')
 assert j['source_sha']==sha(p/'GRAPH_fine.npz') and j['partition_sha']==sha(q/'PARTITIONS.json') and j['raw_sha']==sha(q/'MOMENTS.npz')
 raw=dict(np.load(p/'GRAPH_fine.npz'));a=dict(np.load(q/'MOMENTS.npz'));x=raw['x'];scale=float(raw['scale']);p0=raw['Pi']/scale;C=raw['C']/scale;N=raw['N0']/scale;m=int(raw['inner_count']);ep=float(raw['energy_offset_eV']);states={'initial':N,'train8':raw['N8']/scale,'heldout32':raw['N32']/scale}
 checks=[]
 for name,v in part.items():
  groups=[np.array(g) for g in v['groups']];d=v['degree'];assert np.array_equal(np.sort(np.concatenate(groups)),np.arange(len(x))) and all(np.all(g<m) or np.all(g>=m) for g in groups)
  for label,n in states.items():
   z=a[name+'_'+label];assert np.all(z>0);err=0.
   for g in groups:
    u=(x[g]-x[g][0])/max(x[g][-1]-x[g][0],1e-300)
    for k in range(d+1):err=max(err,abs(math.fsum((z[g]-n[g])*u**k))/math.fsum(n[g]))
   assert err<1e-10
   F=C*(n[m:][None,:]/p0[m:][None,:]-n[:m,None]/p0[:m,None]);G=C*(z[m:][None,:]/p0[m:][None,:]-z[:m,None]/p0[:m,None]);dx=x[:m,None]-x[None,m:]
   errN=abs(math.fsum((G-F).ravel()))/max(math.fsum(abs(F).ravel()),1e-300);errE=abs(math.fsum((dx*(G-F)).ravel()))/max(math.fsum(abs(dx*F).ravel()),1e-300)
   r=j['results'][name]['static'][label];assert abs(errN-r['number_flux_error'])<1e-12 and abs(errE-r['energy_flux_error'])<1e-12
   checks.append(dict(name=name,case=label,relative_moment_error=err,flux_N=errN,flux_E=errE))
  for r in j['results'][name]['dynamics']:
   k=r['steps'];z=a[f'{name}_{k}'];y=a[f'full_{k}'];l=a[f'{name}_{k}_ledger'];assert len(l)==k and np.all(z>0)
   assert abs(math.fsum(z)-math.fsum(N))<2e-10
   assert abs(math.fsum(x*(z-N))+l[-1,2])<2e-9
   assert abs(abs(math.fsum(x*(z-y)))*ep*scale-r['energy_error_eV_H'])<1e-22
 put(q/'SCIENCE_AUDIT.json',dict(scope='same frozen physical graph, positive entropy reconstruction and forward Euler realizability; training initial/N8, heldout N32; all actual explicit full-graph flux evaluations, not runtime acceleration.',results=j['results'],checks=checks,nodes=len(x),time=j['T_seconds'],source_sha=j['source_sha']))
def rei():
 q=roots['REI'];j=load(q/'EVENT_AUDIT.json');t=load(q/'THREE_LEVEL.json');r=load(q/'RUN.json');assert j['raw_sha']==sha(q/'EVENT_AUDIT.npz') and t['raw_sha']==sha(q/'THREE_LEVEL.npz')
 count=sum(3*(v['summary']['delta_counts']['accepted']+1) for v in r['rows']);assert count==sum(v['counts']['PASS'] for v in j['gates'].values()) and all(all(x==0 for y in v.values() for x in y.values()) for v in j['joins'].values())
 a=np.load(q/'THREE_LEVEL.npz')
 for m,v in t['rows'].items():
  assert len(a[m+'_indices'])==v['samples']>1
  for k in v['observables']:
   d=[a[f'{m}_{k}_T{i}_PLUS']-a[f'{m}_{k}_T{i}_ZERO'] for i in range(3)]
   assert np.array_equal(d[1]-d[0],a[f'{m}_{k}_D01_pair']) and np.array_equal(d[2]-d[1],a[f'{m}_{k}_D12_pair'])
 th=load(q/'THRESHOLD.json');cl=load(q/'CLOSURES.json');d=load(q/'DIAGNOSTIC.json')
 assert th['raw_sha']==sha(q/'THRESHOLD.npz') and cl['raw_sha']==sha(q/'CLOSURES.npz') and d['source_files_checked']==126
 for v in d['rows']:
  assert v['exit']==0 and all(sha(q/p)==s for p,s in v['files'].items())
 for c in th['cases']:
  assert len(c['rows'])==56 and all(abs(v['number_balance'])<1e-12*c['initial_photons'] for v in c['rows'])
  assert all(abs(v['energy_balance'])<1e-12*c['initial_photons']*c['first_interval'][0] for v in c['rows'])
  for span in [1,64]:
   rows=[v for v in c['rows'] if v['span']==span and v['lane']=='native'];assert len(rows)==4
   assert rows[0]['reference_boundary_N']==0
   assert rows[-1]['boundary_N']>rows[0]['boundary_N']
   z=[v for v in cl['rows'] if v['case']==c['case'] and v['span']==span]
   assert len(z)==2 and z[0]['boundary_N']==0 and z[1]['boundary_N']>0
 put(q/'SCIENCE_AUDIT.json',dict(scope='immutable T2 continuation and exact original sampled comparison; isolated actual-checkpoint geometry-only native parity and positive alternative moment-closed spectral representations, no modified full history or continuum convergence admission.',gate_rows=count,sample_counts={k:v['samples'] for k,v in t['rows'].items()},event_audit_sha=sha(q/'EVENT_AUDIT.json'),three_level_sha=sha(q/'THREE_LEVEL.json'),threshold_sha=sha(q/'THRESHOLD.json'),closure_sha=sha(q/'CLOSURES.json'),native_checkpoint_cases=th['cases'],nonuniqueness=cl['rows']))
if __name__=='__main__':{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
