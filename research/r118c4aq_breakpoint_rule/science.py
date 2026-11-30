from pathlib import Path
import numpy as np,json,sys,math,hashlib
from scipy.constants import c
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4aq_breakpoint_rule','REC':H/'Downloads/htt_r109_original_rec/research/r118c4aq_reduced_graph','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4aq_characteristic'}
def load(p):return json.loads(p.read_text())
def sha(p):
 d=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):d.update(b)
 return d.hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False,default=lambda z:z.item() if isinstance(z,np.generic) else (_ for _ in ()).throw(TypeError(type(z).__name__)))+'\n')
def mx(x):return float(np.max(np.abs(x)))
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def bass():
 q=roots['BASS'];p=q.parent/'r118c4ap_nested_rule';p0=q.parent/'r118c4ao_coarse_dual';pp=q.parent/'r118c4am_signed_pairs';ref=q.parent/'r118c4ak_angular_goal'
 j=load(q/'MIXED.json');v=load(q/'VALIDATION.json');assert j['lift_sha']==sha(q/'mixed/LIFTED.npz') and v['mixed_sha']==sha(q/'MIXED.json')
 assert all(r['exit']==0 for r in load(q/'COMPILE.json')+load(q/'RUNS.json'))
 def block(a,n,i,lane='hi'):return a[f'{lane}_{i}_{n}_edges'],a[f'{lane}_{i}_{n}_values'],a[f'{lane}_{i}_{n}_E']
 def parent(a,n,i):
  ptr=a[f'ptr{n}'];s=slice(ptr[i],ptr[i+1]);return a[f'edges{n}'][s],a[f'values{n}'][s],a[f'parentE{n}'][i]
 rows=[];replay=[]
 for n in [8,16]:
  W=np.load(p0/f'WEIGHT_{n}.npz');ii,jj=W['edge_i'],W['edge_j'];N=len(W['x']);pred=0
  for r in j['rows']:
   name=r['state'];root=p0 if name=='state1329' else pp;co=root/'angular'/name/'EVENT.npz';fi=root/'joint'/name/'EVENT.npz'
   a,b,d,M,F=[dict(np.load(f)) for f in [co,p/'nested'/name/'NESTED.npz',q/'breakpoint'/name/'BREAKPOINT.npz',q/'mixed'/name/'EVENT.npz',fi]]
   assert r['mixed_sha']==sha(q/'mixed'/name/'EVENT.npz') and r['breakpoint_sha']==sha(q/'breakpoint'/name/'BREAKPOINT.npz')
   oldids={int(k):i for i,k in enumerate(b['indices'])};newids={int(k):i for i,k in enumerate(d['indices'])};sel=set(r['selected']);assert len(sel)==32 and len(newids)==8 and set(newids)<=sel
   assert np.array_equal(a['pairs'][d['indices']],d['pairs']) and np.all(d['pairs'][:,0]!=d['pairs'][:,1])
   S=M[f'S{n}'];assert np.max(S-np.diag(S.diagonal()))<=0 and rel(S,S.T)<1e-13 and rel(W['x']@S,M[f'E{n}'])<2e-9 and mx(S.sum(0))<1e-12*mx(S)
   flat=np.zeros(N*N);E=np.zeros(N)
   for i in range(len(a['pairs'])):
    ed,val,ee=block(d,n,newids[i]) if i in newids else block(b,n,oldids[i]) if i in sel else parent(a,n,i)
    flat[ed]+=val;E+=ee
   assert np.array_equal(flat.reshape(N,N)[ii,jj],-S[ii,jj]) and np.array_equal(E,M[f'E{n}'])
   w=W['W_hold'] if name=='state1329' else W['W'][int(np.flatnonzero(W['state_names']==name)[0])]
   den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral']);direction=math.fsum(-(F[f'S{n}'][ii,jj]-S[ii,jj])*w/den)
   z=next(z for z in v['summary'] if z['state']==name and z['n']==n);assert abs(direction-z['new_remaining'])<1e-15
   replay.append(dict(state=name,n=n,remaining=direction))
   if name!='state1329':pred+=direction
  vals={}
  for name,folder in [('coarse',ref/'runs'/f'angular_{n}'),('fine',ref/'runs'/f'joint_{n}'),('nested',p/'runs'/f'mixed_{n}'),('breakpoint',q/'runs'/f'mixed_{n}')]:
   m=load(folder/'RESULT.json');r=m['rows'][0];a=np.load(folder/'TRAJECTORY.npz');u=a[f'{n}_responsive_2_u'];l=a[f'{n}_responsive_2_ledger'];y=a[f'{n}_responsive_2_dy']
   assert r['status']=='COMPLETE' and r['steps']==3546 and r['min_scaled_stock']>0 and mx(l[:,4:6])<1e-5 and np.isfinite(y).all()
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-r['collision_eV_H'])<1e-19
   ident={k:m[k] for k in ['source_sha','geometry_sha','history_sha','substeps','scale_photons_H']}
   if name=='coarse':anchor=ident;clock=u.copy()
   else:assert ident==anchor and np.array_equal(u,clock)
   vals[name]=dict(recoil=r['collision_eV_H'],number=r['number_ledger_relative'],energy=r['energy_ledger_relative'],stock=r['min_scaled_stock'],seconds=r['seconds'],raw_sha=sha(folder/'TRAJECTORY.npz'))
  a,b,d,e=[vals[k]['recoil'] for k in ['coarse','fine','nested','breakpoint']]
  rows.append(dict(n=n,lanes=vals,coarse_gap=b-a,prior_fraction=abs(b-d)/abs(b-a),breakpoint_fraction=abs(b-e)/abs(b-a),actual_remaining=b-e,directional_remaining=pred))
 family=[]
 for n in [8,16]:
  for f in ['core','wing']:
   r=[z for z in v['rows'] if z['n']==n and z['family']==f]
   family.append(dict(n=n,family=f,count=len(r),old_gross=math.fsum(abs(z['old_defect']) for z in r),new_gross=math.fsum(abs(z['new_defect']) for z in r),old_sign=sum(np.sign(z['old_high_coarse'])==np.sign(z['fine_coarse']) for z in r),new_sign=sum(np.sign(z['new_high_coarse'])==np.sign(z['fine_coarse']) for z in r),old_embed_sign=sum(np.sign(z['old_embed'])==np.sign(z['old_defect']) for z in r),new_embed_sign=sum(np.sign(z['new_embed'])==np.sign(z['new_defect']) for z in r)))
 work=np.array([r['old'] for r in j['work']]).sum(0);new=np.array([r['new'] for r in j['work']]).sum(0)
 # two selected heldout-state core/wing parent higher-order check, separate from mixed history.
 high=[]
 z=dict(np.load(q/'highcheck/BREAKPOINT.npz'));m=dict(np.load(q/'breakpoint/state1329/BREAKPOINT.npz'));F=dict(np.load(p0/'joint/state1329/EVENT.npz'))
 assert np.array_equal(z['indices'],load(q/'CHECK_POOL.json')['indices'])
 for k,i in enumerate(z['indices']):
  j0=int(np.flatnonzero(m['indices']==i)[0]);assert np.array_equal(z['pairs'][k],m['pairs'][j0])
  for n in [8,16]:
   W=np.load(p0/f'WEIGHT_{n}.npz');N=len(W['x']);w=np.zeros(N*N);den=float(F['z0'])*8*np.pi*float(F['nu0'])**2*float(F['dnu'])/c**3*float(F['neutral']);w[W['edge_i']*N+W['edge_j']]=W['W_hold']/den
   con=lambda v:math.fsum(v[1]*w[v[0]])
   old=con(block(m,n,j0));lo=con(block(z,n,k,'lo'));hi=con(block(z,n,k));fine=con(parent(F,n,int(i)))
   high.append(dict(parent=int(i),pair=z['pairs'][k].tolist(),n=n,split7=old,split15=hi,split15_embedded7=lo,prior_fine=fine,split_order_change=hi-old,reference_minus_split15=fine-hi,embedded7_parity=lo-old))
 put(q/'SCIENCE_AUDIT.json',dict(scope='actual two full fixed-owner histories and four source-state 8-block intervention; two independent higher-order local checks, no full continuum bound or fresh same-error speed claim',rows=rows,raw_replay=replay,family=family,holdout=[r for r in v['summary'] if r['state']=='state1329'],higher_order=high,work=dict(old=work.tolist(),new=new.tolist(),sample_ratio=float(new[0]/work[0]),worker_cpu_ratio=float(new[2]/work[2]))))
def rec():
 q=roots['REC'];p=q.parent/'r118c4ao_event_nodes';a=load(q/'RESULT.json');g=load(q/'GUARDED.json');assert a['source_sha']==sha(p/'GRAPH_fine.npz') and a['raw_sha']==sha(q/'REDUCED.npz') and g['source_sha']==sha(q/'REDUCED.npz') and g['raw_sha']==sha(q/'GUARDS.npz')
 raw=np.load(p/'GRAPH_fine.npz');v=np.load(q/'REDUCED.npz');guard=np.load(q/'GUARDS.npz');x=raw['x'];p0=raw['Pi']/float(raw['scale']);N=raw['N0']/float(raw['scale']);C=raw['C']/float(raw['scale']);m=int(raw['inner_count']);ep=float(raw['energy_offset_eV']);scale=float(raw['scale']);T=a['T_seconds'];n=len(x)
 G0=np.zeros((n,n));G0[:m,m:]=C;G0[m:,:m]=C.T;LF=G0.copy();np.fill_diagonal(LF,-LF.sum(1));LF/=p0[None,:]
 out=[]
 for name,r in a['records'].items():
  H,X,p1,G,L,A,B,LA=[v[name+'_'+k] for k in ['H','X','p','G','L','affine_lift','positive_lift','LA']]
  assert np.all(H>=0) and mx(H.sum(1)-1)<1e-15 and mx(H@X-x)<1e-12 and np.array_equal(p1,H.T@p0)
  assert rel(G,H.T@G0@H)<1e-12 and mx(H.T@A-np.eye(len(p1)))<2e-12
  assert rel(LA,H.T@LF@A)<1e-12
  assert mx(L.sum(0))<1e-12*mx(L) and mx(L@p1)<1e-12*mx(G)
  assert np.count_nonzero(A<0)>0
  for lane,L0 in [('positive',L),('affine',LA)]:
   for z in r['dynamics'][lane]:
    k=z['steps'];assert z['completed']==k and z['positive'];y=H.T@N;u=y.copy()
    for _ in range(k):
     u=u+(T/k)*(L0@u);assert min(u)>=0
     if lane=='affine':assert min(A@u)>=0
    assert np.array_equal(u,v[f'{name}_{lane}_{k}'])
    f=v[f'full_{k}'];assert abs(abs(X@u-x@f)*ep*scale-z['energy_error_eV_H'])<1e-22
  t=next(z for z in g['rows'] if z['name']==name);assert t['negative_lift_coefficients']==np.count_nonzero(A<0)
  out.append(dict(name=name,affine_right_inverse=mx(H.T@A-np.eye(len(p1))),positive_lift_moment_defect=mx(H.T@B-np.eye(len(p1))),affine_negative_offdiag=r['affine_negative_offdiagonal'],heldout=r['static']['heldout32'],affine64=r['dynamics']['affine'][-1],positive64=r['dynamics']['positive'][-1],guarded=t))
 put(q/'SCIENCE_AUDIT.json',dict(scope='actual reduced frozen graph and affine candidate; independent matrix identity and raw evolution replay, guarded hot-loop benchmark; no global positivity or live temperature admission',source_sha=a['source_sha'],rows=out))
def rei():
 q=roots['REI'];j=load(q/'EVENT_AUDIT.json');t=load(q/'THREE_LEVEL.json');r=load(q/'RUN.json');assert j['raw_sha']==sha(q/'EVENT_AUDIT.npz') and t['raw_sha']==sha(q/'THREE_LEVEL.npz')
 count=sum(3*(v['summary']['delta_counts']['accepted']+1) for v in r['rows']);assert count==sum(v['counts']['PASS'] for v in j['gates'].values()) and all(all(x==0 for y in v.values() for x in y.values()) for v in j['joins'].values())
 a=np.load(q/'THREE_LEVEL.npz')
 for m,v in t['rows'].items():
  assert len(a[m+'_indices'])==v['samples']>1
  for k in v['observables']:
   d=[a[f'{m}_{k}_T{i}_PLUS']-a[f'{m}_{k}_T{i}_ZERO'] for i in range(3)]
   assert np.array_equal(d[1]-d[0],a[f'{m}_{k}_D01_pair']) and np.array_equal(d[2]-d[1],a[f'{m}_{k}_D12_pair'])
 diag=load(q/'DIAGNOSTIC.json');assert diag['source_files_checked']==126;rows=[]
 source=Path('/mnt/extdrive/workdir/rei_ax11_t2_wave_20261118_v1');f='rust/rei_microphysics/src/hhe_events.rs';m=load(source/'SOURCE_BINDING.json')['files'];assert sha(source/'source'/f)==m[f]['sha256']
 assert 'threshold_ev: [13.598_434_599_702, 24.587_389_011, 54.417_76]' in (source/'source'/f).read_text()
 for rec in diag['rows']:
  case=rec['case'];assert rec['exit']==0 and all(sha(q/p)==s for p,s in rec['files'].items())
  v=np.genfromtxt(q/f'{case}_PACKETS.csv',delimiter=',',names=True,dtype=None,encoding='utf-8');st=np.genfromtxt(q/f'{case}_STAGES.csv',delimiter=',',names=True,dtype=None,encoding='utf-8');assert len(v)==28 and len(st)==240
  assert np.all(st['dt']>0) and np.all(st['stock_replay_error']==0) and np.all(st['source_rate']>0)
  for s in [16,32,64,128]:
   a=v[v['split']==s];p=st[st['split']==s];assert len(a)==7 and len(p)==s and np.array_equal(p['step'],np.arange(1,s+1)) and np.all(a['a_end']==p['a_end'][-1]) and np.all(a['N0']==a['N0'][0]) and np.all(a['U0']==a['U0'][0])
   base=a[a['lane']=='native'][0];assert len(set(a['lane']))==7
   for z in a:
    n=math.fsum([z['N'],z['boundary_N'],z['photo_HI'],z['photo_HeI'],z['photo_HeII'],-z['N0'],-z['source_N']]);u=math.fsum([z['U'],z['boundary_U'],z['absorbed_U'],z['work'],-z['U0'],-z['source_U']]);heat=z['absorbed_U']-z['heat']-math.fsum([13.598434599702*z['photo_HI'],24.587389011*z['photo_HeI'],54.41776*z['photo_HeII']]);scaleN=z['N0']+z['source_N'];scaleU=z['U0']+z['source_U']
    assert abs(n-z['N_defect'])<1e-12*scaleN and abs(u-z['U_defect'])<1e-12*scaleU
    tol=1e-8 if z['lane']=='native' else 1e-10
    assert abs(n)<tol*scaleN and abs(u)<tol*scaleU and abs(heat)<tol*scaleU
    assert np.all([z[k]>=0 for k in ['N','U','source_N','source_U','boundary_N','boundary_U','photo_HI','photo_HeI','photo_HeII','heat']])
    assert abs(z['source_N']-math.fsum(p['source_rate']*p['dt']))<1e-8*scaleN
    assert abs(z['source_N']-base['source_N'])<1e-8*scaleN
    rows.append(dict(case=case,split=s,lane=str(z['lane']),packets=int(z['packets']),a=float(z['a_end']),photo_HI=float(z['photo_HI']),boundary_N=float(z['boundary_N']),Gamma_HI=float(z['Gamma_HI']),heat=float(z['heat']),N_balance_relative=float(abs(n)/scaleN),U_balance_relative=float(abs(u)/scaleU),heat_balance_relative=float(abs(heat)/scaleU),native_event_defect=float(z['native_event_defect']),final_stage_HII=float(p['xHII'][-1])))
  assert len(set(v['a_end']))==1
 put(q/'SCIENCE_AUDIT.json',dict(scope='immutable production T2 and five-segment original-grid replay; isolated actual checkpoint packet transport with native source/gas stage path, source cell resolution and BE/exponential attenuation; no full coupled alternative history or continuum accuracy claim',gate_rows=count,sample_counts={k:v['samples'] for k,v in t['rows'].items()},event_sha=sha(q/'EVENT_AUDIT.json'),three_sha=sha(q/'THREE_LEVEL.json'),diagnostic_sha=sha(q/'DIAGNOSTIC.json'),packet_rows=rows,opacity_cutoff_eV=[13.6,24.59,54.42],binding_eV=[13.598434599702,24.587389011,54.41776],binding_source_sha=m[f]['sha256']))
if __name__=='__main__':{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
