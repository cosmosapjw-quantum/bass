from pathlib import Path
import numpy as np,json,sys,math,hashlib
from scipy.constants import c,h,e,k
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4ar_reference_audit','REC':H/'Downloads/htt_r109_original_rec/research/r118c4ar_driven_reduction','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4ar_coupled_packets'}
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
 q=roots['BASS'];p=q.parent/'r118c4aq_breakpoint_rule';p0=q.parent/'r118c4ao_coarse_dual';pp=q.parent/'r118c4am_signed_pairs';ref=q.parent/'r118c4ak_angular_goal'
 j=load(q/'REFERENCE.json');assert j['lift_sha']==sha(q/'rebase/LIFTED.npz')
 assert all(r['exit']==0 for r in load(q/'COMPILE.json')+load(q/'RUNS.json'))
 def block(a,n,i,lane='hi'):return a[f'{lane}_{i}_{n}_edges'],a[f'{lane}_{i}_{n}_values'],a[f'{lane}_{i}_{n}_E']
 def parent(a,n,i):
  ptr=a[f'ptr{n}'];s=slice(ptr[i],ptr[i+1]);return a[f'edges{n}'][s],a[f'values{n}'][s],a[f'parentE{n}'][i]
 rows=[];replay=[];val=[]
 for n in [8,16]:
  W=np.load(p0/f'WEIGHT_{n}.npz');ii,jj=W['edge_i'],W['edge_j'];N=len(W['x']);pred=0
  for r in j['rows']:
   name=r['state'];root=p0 if name=='state1329' else pp;co=root/'angular'/name/'EVENT.npz';fi=root/'joint'/name/'EVENT.npz'
   paths=[q/f'angular{a}'/name/'REFERENCE.npz' for a in [1,2]]
   a,b,d,M,F=[dict(np.load(f)) for f in [co,*paths,q/'rebase'/name/'EVENT.npz',fi]]
   assert r['mixed_sha']==sha(q/'rebase'/name/'EVENT.npz') and r['prior_joint_sha']==sha(fi) and r['sources']==[sha(t) for t in paths]
   assert np.array_equal(b['indices'],d['indices']) and np.array_equal(a['pairs'][d['indices']],d['pairs'])
   newids={int(k):i for i,k in enumerate(d['indices'])};assert len(newids)==3
   S=M[f'S{n}'];assert np.max(S-np.diag(S.diagonal()))<=0 and rel(S,S.T)<1e-13 and rel(W['x']@S,M[f'E{n}'])<2e-9 and mx(S.sum(0))<1e-12*mx(S)
   flat=np.zeros(N*N);E=np.zeros(N)
   for i in range(len(a['pairs'])):
    ed,v,ee=block(d,n,newids[i]) if i in newids else parent(F,n,i)
    flat[ed]+=v;E+=ee
   assert np.array_equal(flat.reshape(N,N)[ii,jj],-S[ii,jj]) and np.array_equal(E,M[f'E{n}'])
   w=W['W_hold'] if name=='state1329' else W['W'][int(np.flatnonzero(W['state_names']==name)[0])]
   den=float(F['z0'])*8*np.pi*float(F['nu0'])**2*float(F['dnu'])/c**3*float(F['neutral']);weight=np.zeros(N*N);weight[ii*N+jj]=w/den
   con=lambda z:math.fsum(z[1]*weight[z[0]])
   for k,i in enumerate(d['indices']):
    f0=con(parent(F,n,i));a1=con(block(b,n,k));a2=con(block(d,n,k));l=con(block(d,n,k,'lo'));rr=next(v for v in j['validation'] if v['state']==name and v['n']==n and v['parent']==int(i))
    assert max(abs(f0-rr['old_joint']),abs(a1-rr['ang1_hi']),abs(a2-rr['ang2_hi']),abs(l-rr['ang2_lo']))<1e-25
    val.append(rr)
   direction=math.fsum(-(S[ii,jj]-F[f'S{n}'][ii,jj])*w/den)
   assert abs(direction-math.fsum(v['old_ref_delta'] for v in val if v['state']==name and v['n']==n))<1e-15
   replay.append(dict(state=name,n=n,partial_direction=direction,energy_row=rel(W['x']@S,M[f'E{n}'])))
   if name!='state1329':pred+=direction
  vals={}
  for name,folder in [('coarse',ref/'runs'/f'angular_{n}'),('old_joint',ref/'runs'/f'joint_{n}'),('C4AP',q.parent/'r118c4ap_nested_rule'/'runs'/f'mixed_{n}'),('C4AQ',p/'runs'/f'mixed_{n}'),('partial_rebase',q/'runs'/f'rebase_{n}')]:
   m=load(folder/'RESULT.json');r=m['rows'][0];a=np.load(folder/'TRAJECTORY.npz');u=a[f'{n}_responsive_2_u'];l=a[f'{n}_responsive_2_ledger'];y=a[f'{n}_responsive_2_dy']
   assert r['status']=='COMPLETE' and r['steps']==3546 and r['min_scaled_stock']>0 and mx(l[:,4:6])<1e-5 and np.isfinite(y).all()
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-r['collision_eV_H'])<1e-19
   ident={k:m[k] for k in ['source_sha','geometry_sha','history_sha','substeps','scale_photons_H']}
   if name=='coarse':anchor=ident;clock=u.copy()
   else:assert ident==anchor and np.array_equal(u,clock)
   vals[name]=dict(recoil=r['collision_eV_H'],number=r['number_ledger_relative'],energy=r['energy_ledger_relative'],stock=r['min_scaled_stock'],seconds=r['seconds'],raw_sha=sha(folder/'TRAJECTORY.npz'))
  a,b,d,f,z=[vals[k]['recoil'] for k in ['coarse','old_joint','C4AP','C4AQ','partial_rebase']]
  rows.append(dict(n=n,lanes=vals,old_gap=b-a,reference_change=z-b,change_over_old_gap=abs(z-b)/abs(b-a),new_gap=z-a,C4AP_fraction_to_partial=abs(z-d)/abs(z-a),C4AQ_fraction_to_partial=abs(z-f)/abs(z-a),directional_change=pred,nonlinear_direction_difference=z-b-pred))
 fam=[]
 for n in [8,16]:
  for f in ['core','wing','same']:
   a=[r for r in val if r['family']==f and r['n']==n];assert len(a)==4
   fam.append(dict(n=n,family=f,count=len(a),old_reference_difference=math.fsum(abs(v['old_ref_delta']) for v in a),angular_difference=math.fsum(abs(v['angular_delta']) for v in a),embedded_frequency_difference=math.fsum(abs(v['embedded_delta']) for v in a)))
 work={k:np.array([v[k] for v in j['work']]).sum(0).tolist() for k in ['angular1','angular2']}
 put(q/'SCIENCE_AUDIT.json',dict(scope='actual 12 fixed parent blocks x two angular orders, embedded frequency; 9 blocks in three calibration-state partial reference history, state1329 local conditional independent check; not full joint reference or tail certificate',rows=rows,raw_replay=replay,families=fam,holdout=[r for r in val if r['state']=='state1329'],work=work))
def rec():
 q=roots['REC'];p=q.parent/'r118c4ao_event_nodes';a=load(q/'RESULT.json');b=load(q/'FUSED.json');g=np.load(p/'GRAPH_fine.npz');raw=np.load(q/'DRIVEN.npz');m=int(g['inner_count']);x=g['x'][:m];xx=g['x'];scale=float(g['scale']);ep=float(g['energy_offset_eV'])
 assert a['raw_sha']==sha(q/'DRIVEN.npz') and b['data_sha']==sha(q/'DRIVEN.npz') and b['source_sha']==sha(q/'fused.cpp')
 import gzip
 assert hashlib.sha256(gzip.decompress((q/'FUSED_BINARY.gz').read_bytes())).hexdigest()==b['binary_sha']
 kn=[];kmeta=[];coeff=[]
 for z,meta in zip([1300,1100,900],a['knots']):
  p0=q/f'KNOT_{z}.npz';v=dict(np.load(p0));assert meta['raw_sha']==sha(p0) and meta['source_sha']==sha(Path(meta['source_path']))
  assert np.array_equal(v['x'],xx) and np.all(v['C']>=0) and np.all(v['Pi']>0) and np.all(v['N']>0)
  d0=meta['d0'];Pi=8*np.pi*d0/c**3*v['nu']**2*np.exp(-h*v['nu']/(k*meta['T']))*g['wx']/meta['nH'];assert mx((Pi-v['Pi'])/v['Pi'])<1e-12
  C=v['C'];d=C.sum(1)/v['Pi'][:m];b0=C@v['activity'][m:];dx=x[:,None]-xx[None,m:];K=np.sum(dx*C,axis=1)/v['Pi'][:m];H0=float(np.sum(dx*C*v['activity'][m:][None,:]))
  assert max(rel(d,v['d']),rel(b0,v['b']),rel(K,v['K']),abs(H0-float(v['H']))/max(abs(H0),1e-300))<1e-12
  F=C*(v['activity'][m:][None,:]-v['activity'][:m,None]);assert abs(float(np.sum(dx*F))*ep-meta['direct_energy_eV_H_s'])<1e-25
  coeff.append([d,b0/scale,K,H0/scale]);kn.append(v);kmeta.append(meta)
 n=kn[0]['N'][:m]/scale;rows=[];stress=[]
 parts=load(q.parent/'r118c4ap_adaptive_moments/PARTITIONS.json')
 def at(t,ts,knots):
  i=int(np.clip(np.searchsorted(ts,t,side='right')-1,0,1));f=(t-ts[i])/(ts[i+1]-ts[i]);return [(1-f)*a+f*b for a,b in zip(knots[i],knots[i+1])]
 for name in ['base39','uniform78','adaptive156','uniform156']:
  H0,A,X,G=[raw[name+'_'+v] for v in ['H','A','X','G']];groups=[np.array(a) for a in parts[name]['groups'] if a[0]<m];assert mx(H0.T@A-np.eye(len(X)))<2e-12 and mx(H0@X-x)<1e-12
  def solve(y,d,b0,dt):
   M=H0.T@(d[:,None]*A);Q=H0.T@b0;blocks=np.array([M[2*i:2*i+2,2*i:2*i+2] for i in range(len(groups))]);assert np.count_nonzero(blocks)==np.count_nonzero(M)
   return np.linalg.solve(np.eye(2)[None,:,:]+dt*blocks,(y+dt*Q).reshape(-1,2,1)).reshape(-1)
  def go(y,ts,steps,stress0=False):
   y=y.copy();v=n.copy();E=0.;N0=float(y.sum());U0=float(X@y);Nres=Ures=0.;bn=bu=0.;count=0;dt=ts[-1]/steps;refE=0.
   for t in np.arange(1,steps+1)*dt:
    d,b0,K,h0=at(t,ts,coeff);v=(v+dt*b0)/(1+dt*d);refE+=dt*(h0-K@v)
    w=solve(y,d,b0,dt);oldok=bool(np.all(A@y>=0) and np.all(y>=0));newok=bool(np.all(A@w>=0) and np.all(w>=0))
    if oldok and newok:u=A@w
    else:
     u=A@y if oldok else np.zeros(m)
     if not oldok:
      for i,g0 in enumerate(groups):u[g0[0]],u[g0[-1]]=y[2*i:2*i+2]
     assert min(u)>=0 and mx(H0.T@u-y)<2e-12*max(y.max(),1e-300)
     u=(u+dt*b0)/(1+dt*d);w=H0.T@u;count+=1
    assert np.all(w>=0) and np.all(u>=0)
    Q=dt*(h0-K@u);f=w-y;bn-=float(f.sum());bu+=Q-float(X@f);E+=Q;y=w
    Nres=max(Nres,abs(float(y.sum())+bn-N0));Ures=max(Ures,abs(float(X@y)+bu-U0-E))
   return v,y,refE,E,count,Nres,Ures
  for lane,ts in [('physical',np.array(a['clock_seconds'])),('relaxation_ramp',np.array(a['ramp_seconds']))]:
   for steps in [16,32,64,128]:
    v,y,ef,er,count,nres,ures=go(H0.T@n,ts,steps);v0=raw[f'{name}_{lane}_{steps}_full'];y0=raw[f'{name}_{lane}_{steps}_reduced'];assert mx(v-v0)<1e-12 and mx(y-y0)<1e-12
    rr=next(t for t in a['rows'] if t['name']==name and t['clock']==lane and t['steps']==steps)
    assert count==rr['fallback'] and abs(ef*ep*scale-rr['recoil_full_eV_H'])<1e-17 and abs(er*ep*scale-rr['recoil_reduced_eV_H'])<1e-17
    assert nres<1e-10 and ures<1e-9*max(1.,abs(er))
    if steps==128:
     ff=next(t for t in b['rows'] if t['name']==name and t['clock']==lane);assert abs(ff['full_recoil_eV_H']-ef*ep*scale)<1e-17 and abs(ff['reduced_recoil_eV_H']-er*ep*scale)<1e-17
     rows.append(dict(name=name,clock=lane,states=rr['states'],full_states=m,fallback=count,full_recoil=ef*ep*scale,reduced_recoil=er*ep*scale,relative_recoil=rr['relative_recoil'],moment_L1=rr['moment_L1'],python_speedup=rr['timing']['speedup'],compiled_speedup=ff['speedup'],compiled_full_s=ff['full_s'],compiled_reduced_s=ff['reduced_s'],setup_s=rr['setup_s'],number_defect=nres,energy_defect=ures))
  st=next(t for t in a['stress'] if t['name']==name);i=st['stress_bin'];y=H0.T@n;mass=y[2*i:2*i+2].sum();y[2*i:2*i+2]=[0,mass];assert np.any(A@y<0);v,z,ef,er,count,nres,ures=go(y,np.array(a['ramp_seconds']),64,True);assert count==st['fallback_steps'] and count>=1
  stress.append(dict(name=name,steps=count,number_defect=nres,energy_defect=ures))
 put(q/'SCIENCE_AUDIT.json',dict(scope='independent actual fixed-frequency source-knot coefficients and 32 trajectory replays, physical interpolated clock and artificial ramp, open prescribed bath, positive fallback stress, fused C++ actual no-fallback hot-loop benchmark',knots=kmeta,clock_seconds=a['clock_seconds'],ramp_seconds=a['ramp_seconds'],middle_endpoint_interpolation_relative=a['middle_endpoint_interpolation_relative'],rows=rows,stress=stress))
def rei():
 q=roots['REI'];j=load(q/'EVENT_AUDIT.json');t=load(q/'THREE_LEVEL.json');r=load(q/'RUN.json');assert j['raw_sha']==sha(q/'EVENT_AUDIT.npz') and t['raw_sha']==sha(q/'THREE_LEVEL.npz')
 count=sum(3*(v['summary']['delta_counts']['accepted']+1) for v in r['rows']);assert count==sum(v['counts']['PASS'] for v in j['gates'].values()) and all(all(x==0 for y in v.values() for x in y.values()) for v in j['joins'].values())
 a=np.load(q/'THREE_LEVEL.npz')
 for mode,v in t['rows'].items():
  assert len(a[mode+'_indices'])==v['samples']>1
  for k0 in v['observables']:
   d=[a[f'{mode}_{k0}_T{i}_PLUS']-a[f'{mode}_{k0}_T{i}_ZERO'] for i in range(3)]
   assert np.array_equal(d[1]-d[0],a[f'{mode}_{k0}_D01_pair']) and np.array_equal(d[2]-d[1],a[f'{mode}_{k0}_D12_pair'])
 diag=load(q/'DIAGNOSTIC.json');comp=load(q/'COMPRESS_RECEIPT.json');assert diag['source_files_checked']==126 and comp['driver_sha']==diag['patched_driver_sha'];rows=[]
 source=Path('/mnt/extdrive/workdir/rei_ax11_t2_wave_20261118_v1');f='rust/rei_microphysics/src/hhe_events.rs';manifest=load(source/'SOURCE_BINDING.json')['files'];assert sha(source/'source'/f)==manifest[f]['sha256']
 chi=[13.598434599702,24.587389011,54.41776];assert 'threshold_ev: [13.598_434_599_702, 24.587_389_011, 54.417_76]' in (source/'source'/f).read_text()
 for dd in [diag,comp]:
  for rec in dd['rows']:assert rec['exit']==0 and all(sha(q/p)==s for p,s in rec['files'].items())
 for case in ['ZERO','PLUS']:
  zz=np.genfromtxt(q/f'{case}_COUPLED.csv',delimiter=',',names=True,dtype=None,encoding='utf-8');cc=np.genfromtxt(q/f'{case}_COMPRESS.csv',delimiter=',',names=True,dtype=None,encoding='utf-8');st=np.genfromtxt(q/f'{case}_STAGES.csv',delimiter=',',names=True,dtype=None,encoding='utf-8');cs=np.genfromtxt(q/f'{case}_COMPRESS_STAGES.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
  assert len(zz)==18 and len(cc)==3;z=np.r_[zz,cc];st=np.r_[st,cs];assert len(st)==sum(z['split'])
  assert np.all(st['dt']>0) and np.all(st['N']>0) and np.all(st['U']>0) and np.all(st['T']>0) and np.all(st['xHII']>=0)
  assert np.all(z['N0']==z['N0'][0]) and np.all(z['U0']==z['U0'][0]) and np.all(z['a_end']==z['a_end'][0])
  for v in z:
   s=int(v['split']);lane=str(v['lane']);p=st[(st['split']==s)&(st['lane']==lane)];assert len(p)==s and np.array_equal(p['step'],np.arange(1,s+1)) and np.all(np.diff(p['a'])>0) and p['a'][-1]==v['a_end']
   assert all(p[k0][-1]==v[k0] for k0 in ['xHII','xHeII','xHeIII','T','N','U','packets','rhs'])
   n=math.fsum([v['N'],-v['N0'],v['absorbed_N'],v['boundary_N'],-v['source_N']]);U=math.fsum([v['gas_thermal_delta'],v['binding_delta'],v['U'],-v['U0'],v['escaped_U'],v['boundary_U'],v['thermal_work'],v['photon_work'],-v['source_U'],-v['cmb_input']])
   scaleN=v['N0']+v['source_N'];scaleU=v['U0']+v['source_U'];assert abs(n-v['N_defect'])<1e-12*scaleN and abs(U-v['U_defect'])<1e-12*scaleU
   assert abs(n)<1e-8 and abs(U)<1e-8 and v['max_Newton']<1e-11
   pn=math.fsum([v['N'],-v['N0'],v['photo_HI'],v['photo_HeI'],v['photo_HeII'],v['boundary_N'],-v['source_N']])
   assert abs(pn-v['photon_N_defect'])<1e-12*scaleN and abs(v['absorbed_N']-(v['photo_HI']+v['photo_HeI']+v['photo_HeII']))<1e-8
   pu=None;heat=None
   if lane!='native':
    pu=math.fsum([v['U'],-v['U0'],v['absorbed_U'],v['boundary_U'],v['photon_work'],-v['source_U']]);heat=math.fsum([v['absorbed_U'],-v['heat'],*(-chi[k0]*v[kk] for k0,kk in enumerate(['photo_HI','photo_HeI','photo_HeII']))])
    assert abs(pu-v['photon_U_defect'])<1e-12*scaleU and abs(pu)<1e-9*scaleU and abs(heat)<1e-9*scaleU and abs(pn)<1e-9*scaleN and v['stock_parity_error']==0
    assert v['compression_N_relative']<1e-12 and v['compression_U_relative']<1e-12
   ref=zz[(zz['split']==s)&(zz['lane']=='packet_16')][0];native=zz[(zz['split']==s)&(zz['lane']=='native')][0];assert abs(v['source_N']-ref['source_N'])<1e-8*scaleN
   rows.append(dict(case=case,split=s,lane=lane,packets=int(v['packets']),max_packets=int(v['max_packets']),rhs=int(v['rhs']),a=float(v['a_end']),xHII=float(v['xHII']),xHeII=float(v['xHeII']),xHeIII=float(v['xHeIII']),T=float(v['T']),photo_HI=float(v['photo_HI']),boundary_N=float(v['boundary_N']),Gamma_HI=float(v['Gamma_HI']),N_balance=float(n),U_balance=float(U),photon_N_relative=float(abs(pn)/scaleN),photon_U_relative=None if pu is None else float(abs(pu)/scaleU),heat_relative=None if heat is None else float(abs(heat)/scaleU),event_defect=float(v['event_defect']),stage_event_defect=float(v['stage_event_defect']),Newton=float(v['max_Newton']),compression_N=float(v['compression_N_relative']),compression_U=float(v['compression_U_relative']),compression_Gamma=float(v['compression_Gamma_relative']),xHII_minus_uncompressed=float(v['xHII']-ref['xHII']),T_minus_uncompressed=float(v['T']-ref['T']),photo_HI_relative_to_uncompressed=float((v['photo_HI']-ref['photo_HI'])/ref['photo_HI']),xHII_minus_native=float(v['xHII']-native['xHII']),T_minus_native=float(v['T']-native['T']),wall_s=float(v['wall_s'])))
  assert len(set(z['a_end']))==1
 put(q/'SCIENCE_AUDIT.json',dict(scope='original immutable T2 and six-segment sampled replay; actual coupled short radiation-chemistry packet diagnostic using same native implicit chemistry, fixed original angles and initial delta nodes, source energy subdivision and threshold-aligned compression, exact source and separate full local ledger; no global alternative production admission',gate_rows=count,sample_counts={k0:v['samples'] for k0,v in t['rows'].items()},event_sha=sha(q/'EVENT_AUDIT.json'),three_sha=sha(q/'THREE_LEVEL.json'),diagnostic_sha=sha(q/'DIAGNOSTIC.json'),compression_sha=sha(q/'COMPRESS_RECEIPT.json'),binding_eV=chi,binding_source_sha=manifest[f]['sha256'],rows=rows))
if __name__=='__main__':{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
