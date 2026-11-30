from pathlib import Path
import numpy as np,json,sys,math,hashlib
from scipy.constants import c,h,k,e
H=Path.home();roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4as_central_reference','REC':H/'Downloads/htt_r109_original_rec/research/r118c4as_retarded_source','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4as_rate_merge'}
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
 q=roots['BASS'];p=q.parent/'r118c4ar_reference_audit';p0=q.parent/'r118c4ao_coarse_dual';pp=q.parent/'r118c4am_signed_pairs';ref=q.parent/'r118c4ak_angular_goal'
 j=load(q/'REFERENCE.json');assert j['lift_sha']==sha(q/'rebase/LIFTED.npz');assert all(r['exit']==0 for r in load(q/'COMPILE.json')+load(q/'RUNS.json'))
 def block(a,n,i,lane='hi'):return a[f'{lane}_{i}_{n}_edges'],a[f'{lane}_{i}_{n}_values'],a[f'{lane}_{i}_{n}_E']
 def parent(a,n,i):
  ptr=a[f'ptr{n}'];s=slice(ptr[i],ptr[i+1]);return a[f'edges{n}'][s],a[f'values{n}'][s],a[f'parentE{n}'][i]
 rows=[];checks=[];val=[]
 for n in [8,16]:
  W=np.load(p0/f'WEIGHT_{n}.npz');ii,jj=W['edge_i'],W['edge_j'];N=len(W['x']);pred=0
  for r in j['rows']:
   name=r['state'];root=p0 if name=='state1329' else pp;fi=root/'joint'/name/'EVENT.npz';raw=q/'base'/name/'REFERENCE.npz';pr=p/'rebase'/name/'EVENT.npz'
   F,b,d,M,old=[dict(np.load(f)) for f in [fi,p/'angular2'/name/'REFERENCE.npz',raw,q/'rebase'/name/'EVENT.npz',pr]]
   assert r['mixed_sha']==sha(q/'rebase'/name/'EVENT.npz') and r['prior_joint_sha']==sha(fi) and r['prior_rebase_sha']==sha(pr) and r['raw_sha']==sha(raw)
   ids={int(k):i for i,k in enumerate(d['indices'])};bid={int(k):i for i,k in enumerate(b['indices'])};assert len(ids)==len(bid)==3 and not set(ids)&set(bid)
   assert np.array_equal(F['pairs'][d['indices']],d['pairs']) and 450 in ids
   S=M[f'S{n}'];assert np.max(S-np.diag(S.diagonal()))<=0 and rel(S,S.T)<1e-13 and rel(W['x']@S,M[f'E{n}'])<2e-9 and mx(S.sum(0))<1e-12*mx(S)
   flat=np.zeros(N*N);E=np.zeros(N)
   for i in range(len(F['pairs'])):
    ed,v,ee=block(d,n,ids[i]) if i in ids else block(b,n,bid[i]) if i in bid else parent(F,n,i)
    flat[ed]+=v;E+=ee
   assert np.array_equal(flat.reshape(N,N)[ii,jj],-S[ii,jj]) and np.array_equal(E,M[f'E{n}'])
   w=W['W_hold'] if name=='state1329' else W['W'][int(np.flatnonzero(W['state_names']==name)[0])];den=float(F['z0'])*8*np.pi*float(F['nu0'])**2*float(F['dnu'])/c**3*float(F['neutral']);weight=np.zeros(N*N);weight[ii*N+jj]=w/den
   con=lambda z:math.fsum(z[1]*weight[z[0]])
   for i,k0 in ids.items():
    r0=next(v for v in j['validation'] if v['state']==name and v['n']==n and v['parent']==i);assert max(abs(con(parent(F,n,i))-r0['old_joint']),abs(con(block(d,n,k0))-r0['hi']),abs(con(block(d,n,k0,'lo'))-r0['lo']))<1e-25
    if name=='state1329' and i==450:
     for lane in ['frequency15','tail12','angular2_tail12']:
      z=np.load(q/lane/'REFERENCE.npz');assert z['indices'].tolist()==[450];assert abs(con(block(z,n,0))-r0[lane])<1e-25
    val.append(r0)
   delta=math.fsum(-(S[ii,jj]-old[f'S{n}'][ii,jj])*w/den);assert abs(delta-math.fsum(v['ref_delta'] for v in val if v['state']==name and v['n']==n))<1e-15
   checks.append(dict(state=name,n=n,partial_direction=delta,energy_row=rel(W['x']@S,M[f'E{n}'])))
   if name!='state1329':pred+=delta
  vals={}
  for label,f in [('coarse',ref/'runs'/f'angular_{n}'),('joint',ref/'runs'/f'joint_{n}'),('C4AR',p/'runs'/f'rebase_{n}'),('C4AS',q/'runs'/f'rebase_{n}')]:
   m=load(f/'RESULT.json');r=m['rows'][0];z=np.load(f/'TRAJECTORY.npz');u=z[f'{n}_responsive_2_u'];l=z[f'{n}_responsive_2_ledger'];assert r['steps']==3546 and r['status']=='COMPLETE' and r['min_scaled_stock']>0 and mx(l[:,4:6])<1e-5
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-r['collision_eV_H'])<1e-19
   ident={k:m[k] for k in ['source_sha','geometry_sha','history_sha','substeps','scale_photons_H']}
   if label=='coarse':anchor=ident;clock=u.copy()
   else:assert ident==anchor and np.array_equal(u,clock)
   vals[label]=r['collision_eV_H']
  a,b,d,z=[vals[k] for k in ['coarse','joint','C4AR','C4AS']]
  rows.append(dict(n=n,lanes=vals,new_change=z-d,change_over_old_gap=abs(z-d)/abs(b-a),cumulative_change=z-b,directional_change=pred,nonlinear_difference=z-d-pred))
 hold=[]
 for r in val:
  if r['state']=='state1329' and r['family']=='central':
   hold.append(dict(n=r['n'],base=r['hi'],old_joint=r['old_joint'],embedded=r['embed'],frequency15=r['frequency15']-r['hi'],tail12=r['tail12']-r['hi'],angular2=r['angular2_tail12']-r['tail12'],old_reference=r['ref_delta']))
 put(q/'SCIENCE_AUDIT.json',dict(scope='six selected blocks per source; actual central 8,8 local frequency, cutoff and angular discrepancies; no full reference or rigorous tail bound',rows=rows,holdout=hold,validation=val,replay=checks,work=j['work']))
def rec():
 q=roots['REC'];a=load(q/'RESULT.json');cap=load(q/'CAPTURE.json');z=np.load(q/'CAPTURE.npz');g=np.load(q.parent/'r118c4ao_event_nodes/GRAPH_fine.npz');prior=q.parent/'r118c4al_geometric_owner/center_match_geo_event_joint_16_1773_fixed_s1.npz';old=np.load(prior);new=np.load(q/'REPLAY.npz')
 assert cap['capture_sha']==sha(q/'CAPTURE.npz') and cap['archive_sha']==sha(prior) and cap['replay_sha']==sha(q/'REPLAY.npz') and a['raw_sha']==sha(q/'HISTORY.npz')
 assert np.array_equal(new['u'],old['u'][:129]) and np.array_equal(new['u'][1:],z['clock'][:,0]) and np.all(z['occupation']>0)
 assert mx(np.einsum('tr,trf->tf',z['weights'],z['rays'])-z['occupation'])<1e-20
 raw=np.load(q/'HISTORY.npz');xx=g['x'];m=int(g['inner_count']);x=xx[:m];y=xx[m:];scale=float(g['scale']);ep=float(g['energy_offset_eV']);d0=ep*e/h;u,xi,T,H0,nh,Tr=z['clock'].T
 ns=z['nu'];idx=np.argsort(ns);ns=ns[idx];nu=np.load(q/'KNOT_1.npz')['nu'];act=np.array([np.interp(nu,ns,b*np.exp(h*ns/(k*t))) for b,t in zip(z['occupation'][:,idx],T)]);Pi=np.array([8*np.pi*d0/c**3*nu*nu*np.exp(-h*nu/(k*t))*g['wx']/p for t,p in zip(T,nh)])
 assert rel(act,raw['activity'])<1e-12 and rel(Pi,raw['Pi'])<1e-12
 C=[];eta=1-xi
 for i in [1,64,128]:
  b=np.load(q/f'KNOT_{i}.npz');meta=load(q/f'KNOT_{i}.json');assert meta['raw_sha']==sha(q/f'KNOT_{i}.npz') and meta['capture_sha']==sha(q/'CAPTURE.npz')
  assert np.all(b['C']>=0) and rel(b['Pi'],Pi[i-1])<1e-12 and rel(b['activity'],act[i-1])<1e-12
  F=b['C']*(act[i-1,m:][None,:]-act[i-1,:m,None]);assert abs(np.sum((x[:,None]-y[None,:])*F)*ep-meta['direct_energy_eV_H_s'])<1e-25;C.append(b['C']/eta[i-1])
 n=raw['N0'].copy();ts=raw['time_s'];E=0.;D=[];B=[];K=[];Q=[]
 for i in range(128):
  j=0 if i<64 else 1;a0,b0=[0,63] if j==0 else [63,127];f=(T[i]-T[a0])/(T[b0]-T[a0]);M=eta[i]*((1-f)*C[j]+f*C[j+1]);dx=x[:,None]-y[None,:]
  d=M.sum(1)/Pi[i,:m];b=M@act[i,m:]/scale;k0=np.sum(dx*M,axis=1)/Pi[i,:m];q0=float(np.sum(dx*M*act[i,m:][None,:]))/scale
  D.append(d);B.append(b);K.append(k0);Q.append(q0)
  assert rel(d,raw['loss_coeff'][i])<1e-12 and rel(b,raw['source_coeff'][i])<1e-12 and rel(k0,raw['energy_loss'][i])<1e-12
  if i:
   dt=ts[i]-ts[i-1];n=(n+dt*b)/(1+dt*d);E+=dt*(q0-k0@n)
 assert mx(n-raw['full'])<1e-12 and abs(E*ep*scale-load(q/'RESULT.json')['full_recoil'])<1e-18
 rows=[];parts=load(q.parent/'r118c4ap_adaptive_moments/PARTITIONS.json');N0=raw['N0']
 for r in load(q/'RESULT.json')['rows']:
  name,lane=r['name'],r['lane'];HH=raw[name+'_H'];X=raw[name+'_X'];groups=[np.array(a0) for a0 in parts[name]['groups'] if a0[0]<m];v=HH.T@N0;v0=v.copy();E=0.;nf=0
  for i in range(1,128):
   p=Pi[i if lane=='moving' else 63,:m]/scale;A=np.zeros_like(HH)
   for j,g0 in enumerate(groups):
    H1=HH[g0,2*j:2*j+2];P=p[g0,None]*H1;A[g0,2*j:2*j+2]=P@np.linalg.inv(H1.T@P)
   assert mx(HH.T@A-np.eye(len(X)))<2e-12
   dt=ts[i]-ts[i-1];mat=np.array([HH[g0,2*j:2*j+2].T@(D[i][g0,None]*A[g0,2*j:2*j+2]) for j,g0 in enumerate(groups)])
   w=np.linalg.solve(np.eye(2)[None,:,:]+dt*mat,(v+dt*(HH.T@B[i])).reshape(-1,2,1)).ravel()
   if np.any(v<0) or np.any(w<0) or np.any(A@v<0) or np.any(A@w<0):
    n1=A@v
    if np.any(n1<0):
     n1=np.zeros(m)
     for j,g0 in enumerate(groups):n1[g0[0]],n1[g0[-1]]=v[2*j:2*j+2]
    assert np.all(n1>=0) and mx(HH.T@n1-v)<1e-12
    n1=(n1+dt*B[i])/(1+dt*D[i]);w=HH.T@n1;nf+=1
   else:n1=A@w
   assert np.all(w>=0) and np.all(n1>=0);E+=dt*(Q[i]-K[i]@n1);v=w
  key=f'{name}_{lane}';l=raw[key+'_ledger'];assert nf==r['fallback'] and mx(v-raw[key+'_final'])<1e-12 and abs(E*ep*scale-r['recoil_eV_H'])<1e-18
  assert mx(l[:,0]+l[:,2]-v0.sum())<1e-10 and mx(l[:,1]+l[:,3]-X@v0-l[:,4])<1e-9
  rows.append(r)
 meta=load(q/'RESULT.json');put(q/'SCIENCE_AUDIT.json',dict(scope=meta['scope'],capture=cap,knots=meta['knots'],clock_seconds=meta['clock_seconds'],full_recoil=meta['full_recoil'],kernel_holdout_relative=meta['kernel_holdout_relative'],sparse=meta['sparse'],rows=rows))
def rei():
 q=roots['REI'];j=load(q/'EVENT_AUDIT.json');t=load(q/'THREE_LEVEL.json');r=load(q/'RUN.json');assert j['raw_sha']==sha(q/'EVENT_AUDIT.npz') and t['raw_sha']==sha(q/'THREE_LEVEL.npz')
 count=sum(3*(v['summary']['delta_counts']['accepted']+1) for v in r['rows']);assert count==sum(v['counts']['PASS'] for v in j['gates'].values()) and all(all(x==0 for y in v.values() for x in y.values()) for v in j['joins'].values())
 a=np.load(q/'THREE_LEVEL.npz')
 for mode,v in t['rows'].items():
  assert len(a[mode+'_indices'])==v['samples']>1
  for k0 in v['observables']:
   d=[a[f'{mode}_{k0}_T{i}_PLUS']-a[f'{mode}_{k0}_T{i}_ZERO'] for i in range(3)]
   assert np.array_equal(d[1]-d[0],a[f'{mode}_{k0}_D01_pair']) and np.array_equal(d[2]-d[1],a[f'{mode}_{k0}_D12_pair'])
 diag=load(q/'DIAGNOSTIC.json');assert diag['source_files_checked']==126;rows=[]
 source=Path('/mnt/extdrive/workdir/rei_ax11_t2_wave_20261118_v1');f='rust/rei_microphysics/src/hhe_events.rs';manifest=load(source/'SOURCE_BINDING.json')['files'];assert sha(source/'source'/f)==manifest[f]['sha256']
 chi=[13.598434599702,24.587389011,54.41776];assert 'threshold_ev: [13.598_434_599_702, 24.587_389_011, 54.417_76]' in (source/'source'/f).read_text()
 for dd in [diag]:
  for rec in dd['rows']:assert rec['exit']==0 and all(sha(q/p)==s for p,s in rec['files'].items())
 for case in ['ZERO','PLUS']:
  zz=np.genfromtxt(q/f'{case}_COUPLED.csv',delimiter=',',names=True,dtype=None,encoding='utf-8');st=np.genfromtxt(q/f'{case}_STAGES.csv',delimiter=',',names=True,dtype=None,encoding='utf-8')
  assert len(zz)==22;z=zz;assert len(st)==sum(z['split'])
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
    assert v['compression_N_relative']<1e-11 and v['compression_U_relative']<1e-11
    if lane.startswith('rate_'):assert v['compression_feature_relative']<=10.**(-int(lane.split('_')[-1]))+2e-12
   ref=zz[(zz['split']==s)&(zz['lane']==('packet_16' if s<=256 else 'rate_16_8'))][0];native=zz[(zz['split']==s)&(zz['lane']=='native')][0];assert abs(v['source_N']-ref['source_N'])<1e-8*scaleN
   rows.append(dict(case=case,split=s,lane=lane,packets=int(v['packets']),max_packets=int(v['max_packets']),rhs=int(v['rhs']),a=float(v['a_end']),xHII=float(v['xHII']),xHeII=float(v['xHeII']),xHeIII=float(v['xHeIII']),T=float(v['T']),photo_HI=float(v['photo_HI']),boundary_N=float(v['boundary_N']),Gamma_HI=float(v['Gamma_HI']),N_balance=float(n),U_balance=float(U),photon_N_relative=float(abs(pn)/scaleN),photon_U_relative=None if pu is None else float(abs(pu)/scaleU),heat_relative=None if heat is None else float(abs(heat)/scaleU),event_defect=float(v['event_defect']),stage_event_defect=float(v['stage_event_defect']),Newton=float(v['max_Newton']),compression_N=float(v['compression_N_relative']),compression_U=float(v['compression_U_relative']),compression_feature=float(v['compression_feature_relative']),xHII_minus_reference=float(v['xHII']-ref['xHII']),T_minus_reference=float(v['T']-ref['T']),photo_HI_relative_to_reference=float((v['photo_HI']-ref['photo_HI'])/ref['photo_HI']),xHII_minus_native=float(v['xHII']-native['xHII']),T_minus_native=float(v['T']-native['T']),wall_s=float(v['wall_s'])))
  assert len(set(z['a_end']))==1
 put(q/'SCIENCE_AUDIT.json',dict(scope='original immutable T2 and seven-segment sampled replay; actual 1024-increment coupled radiation-chemistry packet diagnostic; reference packet_16 at 128/256 and rate_16_8 at 512 using same native implicit chemistry, fixed original angles and initial delta nodes, source energy subdivision and threshold-aligned compression, exact source and separate full local ledger; no global alternative production admission',gate_rows=count,sample_counts={k0:v['samples'] for k0,v in t['rows'].items()},event_sha=sha(q/'EVENT_AUDIT.json'),three_sha=sha(q/'THREE_LEVEL.json'),diagnostic_sha=sha(q/'DIAGNOSTIC.json'),binding_eV=chi,binding_source_sha=manifest[f]['sha256'],rows=rows))

if __name__=='__main__':{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
