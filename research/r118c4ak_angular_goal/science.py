from pathlib import Path
import numpy as np, json, sys, math, hashlib, os
from scipy.constants import h,k,c
from numpy.polynomial.legendre import leggauss
H=Path.home()
roots={'BASS':H/'worktrees/bass-r109-native-20261124/research/r118c4ak_angular_goal','REC':H/'Downloads/htt_r109_original_rec/research/r118c4ak_ownership_clock','REI':H/'worktrees/rei-htt-thomson-20261124/research/r118c4ak_endpoint_clock'}
def load(p):return json.loads(p.read_text())
def sha(p):
 d=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(2**20),b''):d.update(b)
 return d.hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def fmax(x):return float(np.max(np.abs(x)))
def factorial(a):
 a,b,c,d=map(float,a)
 return dict(baseline=a,frequency=b,angular=c,joint=d,frequency_effect=.5*(b-a+d-c),angular_effect=.5*(c-a+d-b),interaction=d-b-c+a,delta_joint=d-a)
def bass():
 q=roots['BASS']; p=q.parent; ref=p/'r118c4aj_quadrature_schur'
 states=load(p/'r118c4aa_calibrated_source/SOURCE_BINDING.json')['states'][1:]
 assert len(states)==3 and all(a['exit']==0 for a in load(q/'COMPILE.json')) and all(a['exit']==0 for a in load(q/'RUNS.json'))
 rows=[];time=[]
 for n in (8,16):
  old=ref/'runs'/('n8_q2_lift' if n==8 else 'n16_q2_rank')
  meta=load(old/'RESULT.json'); z=np.load(old/'TRAJECTORY.npz'); dy=z[f'{n}_responsive_2_dy']; clock=z[f'{n}_responsive_2_u'];scale=meta['scale_photons_H']
  for st in states:
   name=st['name']; files=[p/'r118c4ai_resolution'/name/'EVENT.npz',ref/name/'EVENT.npz',q/'angular'/name/'EVENT.npz',q/'joint'/name/'EVENT.npz']
   zs=[np.load(f) for f in files];x=zs[0][f'x{n}']; ss=[a[f'S{n}'] for a in zs]
   for a,S in zip(zs,ss):
    for key in ['pairs',f'x{n}','nu0','dnu','z0','temperature','neutral']:assert np.array_equal(a[key],zs[0][key]),(name,key)
    assert S.shape==(len(x),len(x)); assert rel(S,S.T)<1e-13
    off=S.copy();np.fill_diagonal(off,0);assert np.max(off)<=0
    assert fmax(S.sum(0))<=1e-12*max(fmax(S),1e-300)
    assert rel(S@x,a[f'E{n}'])<1e-8
   T,Tr,nh=st['T'],st['Tr'],st['nHI']/(1-st['x']);nu,d=map(float,[zs[0]['nu0'],zs[0]['dnu']])
   faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];l,r=faces[:-1],faces[1:];gl,gw=leggauss(12)
   v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
   m=w*(1+d*v/nu)**2;zr=np.exp(-h*d*v/(k*T));pi=(m*zr).sum(1)
   f0=np.exp(-h*(nu+d*v)/(k*Tr));zz=np.expm1(h*d*v/k*(1/T-1/Tr))
   a0=8*np.pi*nu**2*d/c**3/nh/scale*np.exp(-h*nu/(k*Tr))
   ar=a0*(m*zr*(zz+f0)/(1-f0)).sum(1)/pi
   i=2*st['index'];assert abs(clock[i]-st['u'])<1e-13
   ac=ar+dy[i]/pi
   ii,jj=np.triu_indices(len(x),1);wx=x[ii]-x[jj];wa=ac[ii]-ac[jj]
   goals=[];gross=[];form=[]
   for S in ss:
    terms=-S[ii,jj]*wx*wa
    # Signed raw kernel functional; sign minus to match collision energy convention.
    goal=-math.fsum(terms); chk=-float(x@S@ac)
    assert abs(goal-chk)<1e-7*max(math.fsum(abs(terms)),1e-300),(name,n,goal,chk)
    goals.append(goal);gross.append(math.fsum(abs(terms)))
    form.append(float(np.sin(x)@S@np.sin(x)))
   fac=factorial(goals);fg=factorial(form)
   rows.append(dict(n=n,state=name,hashes=[sha(f) for f in files],goal=fac,goal_gross=gross,goal_delta_gross_relative=abs(fac['delta_joint'])/max(gross[0],gross[-1],1e-300),graph_joint_relative=rel(ss[-1],ss[0]),sine_form=fg,reference_spectrum_sha=sha(old/'TRAJECTORY.npz')))
  vals={}
  dirs={'frequency':old,'angular':q/'runs'/f'angular_{n}','joint':q/'runs'/f'joint_{n}','historical_base':p/('r118c4ah_temporal_sparse' if n==8 else 'r118c4ai_resolution')/'runs'/f'n{n}_q2_event'}
  for lane,path in dirs.items():
   m=load(path/'RESULT.json'); a=m['rows'][0]; data=np.load(path/'TRAJECTORY.npz')
   assert a['status']=='COMPLETE' and a['steps']==3546 and a['min_scaled_stock']>0
   assert all(m[key]==meta[key] for key in ['source_sha','geometry_sha','history_sha','substeps'])
   l=data[f'{n}_responsive_2_ledger']; u=data[f'{n}_responsive_2_u'];assert np.array_equal(u,clock)
   assert abs(math.fsum(l[:,0])*m['scale_photons_H']-a['collision_eV_H'])<1e-19
   assert fmax(l[:,4:6])<1e-5
   vals[lane]=dict(recoil=a['collision_eV_H'],steps=a['steps'],stock=a['min_scaled_stock'],number=a['number_ledger_relative'],energy=a['energy_ledger_relative'],seconds=a['seconds'],graph_sha=m['positive_sha'],raw_sha=sha(path/'TRAJECTORY.npz'))
  # Exact graph identity of historical F00 is not presumed; compute angular increment on frequency-lift lane.
  time.append(dict(n=n,lanes=vals,joint_minus_frequency=vals['joint']['recoil']-vals['frequency']['recoil'],angular_minus_historical=vals['angular']['recoil']-vals['historical_base']['recoil'],historical_factorial_descriptive=factorial([vals[v]['recoil'] for v in ['historical_base','frequency','angular','joint']])))
 put(q/'SCIENCE_AUDIT.json',dict(scope='frozen source and geometry, finite scalar COM kernel, three physical states; raw weak functional on actual frequency-lift spectrum; historical temporal base not asserted graph-identical; not continuum certification',factorial=rows,temporal=time,completed_histories=4))
def rec():
 q=roots['REC']; p=q.parent/'r118c4aj_return_center';rows={}
 run=load(q/'RUNS.json');assert len(run)==7
 for r in run:
  assert r['exit']==0
  mode=r['mode'];s=r['substeps'];tag=f'{mode}_s{s}';name=f'center_match_{mode}_8_128_fixed_s{s}';f=q/(name+'.npz');m=load(q/(name+'.json'));z=np.load(f);l=z['ledger'];u=z['u'];dt=np.diff(u);it=z['interface'];ct=z['center'];assert m['status']=='COMPLETE' and m['steps']==128*s
  assert m['code_sha']==sha(q/'center.py') and len(dt)==len(l)==len(it)==len(ct)==128*s
  assert np.all(dt>0) and np.isfinite(it).all()
  assert abs(math.fsum(l[:,0])*m['scale_photons_H']-m['recoil_eV_H'])<1e-19
  assert fmax(l[:,4:6])<1e-5 and m['min_scaled_stock']>0 and m['min_positive']>0
  rr=fmax(np.diff(z['gas_x'])-dt*l[:,6]);assert rr<1e-13
  ratio=np.max(it[:,:,5]/np.maximum(it[:,:,4],1e-300));assert ratio<1e-9
  inte=np.einsum('i,ijk->jk',dt,it)
  energy_ratio=math.fsum(ct[:,7])/float(dt@ct[:,0])
  entry=dict(recoil=m['recoil_eV_H'],x=m['final_x'],center_n=m['center_photon_number'],center_energy=m['center_photon_energy_eV_H'],center_energy_ratio_eV=energy_ratio,integrated_interface=inte.tolist(),pair_decomp_relative=float(ratio),root_residual=rr,number=m['number_ledger'],energy=m['energy_ledger'],stock=m['min_scaled_stock'],steps=m['steps'],raw_sha=sha(f))
  if mode in ['cut','outer'] and s==1:
   prev=np.load(p/f'center_match_{mode}_8_1773_fixed_s1.npz')
   entry['prior_prefix_maxabs']={key:fmax(z[key]-prev[key][:len(z[key])]) for key in ['u','gas_x','dy','source']}
  rows[tag]=entry
 contrasts={}
 for s in [1,2]:
  c0,mid,o=[rows[f'{v}_s{s}'] for v in ['cut','half','outer']]
  contrasts[str(s)]={key:dict(outer_minus_cut=o[key]-c0[key],half_minus_midpoint=mid[key]-.5*(c0[key]+o[key])) for key in ['recoil','x','center_energy','center_n']}
 clock={}
 for mode in ['cut','half','outer']:
  z1=np.load(q/f'center_match_{mode}_8_128_fixed_s1.npz');z2=np.load(q/f'center_match_{mode}_8_128_fixed_s2.npz')
  assert np.array_equal(z1['u'],z2['u'][::2])
  clock[mode]={'s2_minus_s1':{k:rows[f'{mode}_s2'][k]-rows[f'{mode}_s1'][k] for k in ['recoil','x','center_energy','center_n']},'matched_x_maxabs':fmax(z2['gas_x'][::2]-z1['gas_x'])}
 clock['half']['s4_minus_s2']={k:rows['half_s4'][k]-rows['half_s2'][k] for k in ['recoil','x','center_energy','center_n']}
 z2=np.load(q/'center_match_half_8_128_fixed_s2.npz');z4=np.load(q/'center_match_half_8_128_fixed_s4.npz');assert np.array_equal(z2['u'],z4['u'][::2])
 put(q/'SCIENCE_AUDIT.json',dict(scope='conditional fixed T, first 128 owner intervals; interface energy is signed native population-coordinate moment, not gas thermal deposition; omitted channel ownership not identified by interpolation',rows=rows,contrasts=contrasts,clock=clock,first_failure='cancellation in uncentered float64 diagnostic',second_failure='local variable shadow of rate; fixed before these seven runs',repair_sha=sha(q/'center.py')))
def rei():
 import pandas as pd
 q=roots['REI'];temp=H/'r118c4ak_rei_ax11_run';runs=load(q/'RUN.json')['rows']; hist={};gates={}
 for r in runs:
  case=r['case'];f=temp/case/'history.csv';assert sha(f)==r['manifest']['history.csv'];z=pd.read_csv(f);hist[case]=z
  a=np.asarray(z.a);t=np.asarray(z.time_s);assert np.all(np.diff(a)>0) and np.all(np.diff(t)>0)
  assert r['summary']['delta_counts']['accepted']==65536 and r['summary']['delta_counts']['rejects']==0
  led=temp/case/'ledgers.csv';assert sha(led)==r['manifest']['ledgers.csv'];g=pd.read_csv(led);assert set(g.status)=={'PASS','VALUE'};g=g[g.status=='PASS'];assert len(g)==3*65537 and set(g.ledger_name)=={'photon_count','augmented_energy_eV_per_H','J1_eV_per_H'}
  gates[case]=dict(rows=len(g),max_ratio=float(np.max(np.abs(g.residual)/g.tolerance)),a_end=r['summary']['a_end'],counts=r['summary']['end_counts'])
 z,p=hist['ZERO'],hist['PLUS'];amin=max(z.a.min(),p.a.min());amax=min(z.a.max(),p.a.max());a=np.linspace(amin,amax,2049);tz=np.interp(a,z.a,z.time_s);tp=np.interp(a,p.a,p.time_s)
 keep=(tp>=z.time_s.min())&(tp<=z.time_s.max());a,tz,tp=a[keep],tz[keep],tp[keep]
 t=np.linspace(max(z.time_s.min(),p.time_s.min()),min(z.time_s.max(),p.time_s.max()),2049)
 def stats(v):return dict(min=float(np.min(v)),max=float(np.max(v)),maxabs=fmax(v),mean_abs=float(np.mean(abs(v))))
 fields=['x_HII','x_HeII','x_HeIII','temperature_K','photon_n_per_H','photon_u_eV_per_H'];obs={}
 for key in fields:
  za=np.interp(a,z.a,z[key]);pa=np.interp(a,p.a,p[key]);ztp=np.interp(tp,z.time_s,z[key]);dtp=pa-ztp;clock=ztp-za;da=pa-za
  assert fmax(da-dtp-clock)<1e-12*max(fmax(pa),fmax(za),1e-300)
  obs[key]=dict(matched_a=stats(da),matched_proper_time=stats(np.interp(t,p.time_s,p[key])-np.interp(t,z.time_s,z[key])),at_plus_time=stats(dtp),zero_clock_component=stats(clock),decomposition_residual=fmax(da-dtp-clock))
 milestones={}
 for case,frame in hist.items():
  xs=np.asarray(frame.x_HII); out={}
  for lev in [.1,.5,.9]:
   j=np.where((xs[:-1]<lev)&(xs[1:]>=lev))[0]
   if xs[0]>=lev:out[str(lev)]={'status':'LEFT_CENSORED_SEGMENT'}
   elif len(j):
    i=int(j[0]);f=(lev-xs[i])/(xs[i+1]-xs[i]);out[str(lev)]={'status':'CROSSING','a':float(frame.a.iloc[i]+f*(frame.a.iloc[i+1]-frame.a.iloc[i])),'time_s':float(frame.time_s.iloc[i]+f*(frame.time_s.iloc[i+1]-frame.time_s.iloc[i]))}
   else:out[str(lev)]={'status':'NOT_REACHED_IN_SEGMENT'}
  milestones[case]=out
 put(q/'CLOCK_SCIENCE.json',dict(scope='matched domains, actual T2 segment only; exact interpolant clock decomposition, no full-history milestone claim',gates=gates,matched_a=[float(a[0]),float(a[-1])],matched_time_s=[float(t[0]),float(t[-1])],clock_shift_s=stats(tp-tz),observables=obs,milestones=milestones))
def main():{'BASS':bass,'REC':rec,'REI':rei}[sys.argv[1]]()
if __name__=='__main__':main()
