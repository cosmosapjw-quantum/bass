"""Evidence audit, optional Python; computational kernels are Rust."""
from pathlib import Path
import hashlib,json,re,ast,numpy as np
Q=Path(__file__).resolve().parent;W=Q.parents[1];A=Q/'axial'
sha=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def data(p):return np.genfromtxt(p,names=True,delimiter=',',dtype=None,encoding=None,ndmin=1)
def finite(a):return all(np.isfinite(a[k]).all() for k in a.dtype.names if a[k].dtype.kind in 'fiu')
def exits(p):return {f.stem:int(f.read_text()) for f in p.glob('*.exit')}
def count(f):
 s=f.read_text();assert 'test result: FAILED' not in s and 'error: test failed' not in s
 return sum(map(int,re.findall(r'test result: ok\. (\d+) passed;',s)))
assert all(x==0 for x in exits(A).values()) and len(exits(A))==80
ax={}
for p in sorted(A.glob('*.csv')):
 a=data(p);assert len(a)>1 and finite(a) and abs(a['u'][-1]-1.3)<1e-12 and np.all(np.diff(a['u'])>0)
 t=p.with_suffix('.log').read_text()
 d={k:float(v) for k,v in re.findall(r'(\w+)=([-+.0-9eE]+)',t.splitlines()[0])}
 d['memory']=ast.literal_eval(re.search(r'MEMORY (\[.*\])',t).group(1))
 if 'WEINBERG' in t:d['weinberg']=float(re.search(r'WEINBERG (\S+)',t).group(1))
 assert d['memory'][1]<1e-12 and np.isfinite(list(d['memory'])).all()
 d['constraint_above_diagnostic_1e7']=d['gauss']>=1e-7
 if p.stem.startswith('budget_'):
  c=(a['H']**2-a['rho']-0.48*np.exp(-3*a['u'])-a['s']**2)/a['H']**2
  d['sampled_constraint_spent']=float(np.sum(abs(np.diff(c))))
  assert d['gauss']<1.0001e-8 and d['sampled_constraint_spent']<=1.0001e-8
 # Prior unbudgeted/coarse runs are retained as failed diagnostic checks,
 # not silently admitted at a relaxed tolerance.
 ax[p.stem]=d
g=[json.loads(f.read_text()) for f in sorted(A.glob('gauge*.json'))]
s=[json.loads(f.read_text()) for f in sorted(A.glob('separate*.json'))]
assert len(g)==16 and len(s)==12
gmax=np.max(np.abs(g),axis=0);smax=np.max(np.abs(s),axis=0)
assert max(gmax[:3])<1e-12 and smax[0]<3e-8 and smax[1]<3e-9
ga={}
for p in sorted(Q.glob('GAUGE*.csv')):
 a=data(p);assert len(a)==9 and finite(a) and int(p.with_suffix('.exit').read_text())==0
 assert np.max(a['spatial_n'])<1e-12 and np.max(a['spatial_g'])<1e-12
 ga[p.stem]={k:float(max(abs(a[k]))) for k in a.dtype.names[2:]}
assert len(ga)==7
assert ga['GAUGE_S0.00125_L12_B0.15']['full_direct']<1e-3
for p in Q.glob('guard_*.exit'):
 assert p.read_text().strip()!='0' and 'flat-symbol mode rejected' in p.with_suffix('.log').read_text() and not p.with_suffix('').exists()
rec={}
for p in sorted(Q.glob('REC_*.csv')):
 a=data(p);assert finite(a)
 code=int(p.with_suffix('.exit').read_text());refused=p.stem=='REC_new_canonical_zero'
 assert code==(1 if refused else 0)
 assert np.all((a['x']>0)&(a['x']<1)) and np.all(a['T']>0) and np.all(a['kappa_u']>=0)
 live=a[a['mode']=='live']
 if len(live):
  assert np.max(abs(live['gas_res']))<1e-13 and np.max(abs(live['thermal_K']))<1.5e-8 and np.max(abs(live['energy_eV_H']))<5e-14
 rec[p.stem]=dict(steps=len(a)-1,live=len(live),exit=code,x=float(a['x'][-1]),T=float(a['T'][-1]),max_hot_K=float(max(a['T']-a['Tr'])),tau=float(np.trapezoid(a['kappa_u'],a['u'])),max_energy=float(max(abs(live['energy_eV_H']),default=0.)))
assert len(rec)==11
rp={}
for mo in ['canonical','finite20','canonical561']:
 a,b=[data(Q/f'REC_{k}_{mo}.csv') for k in ['old','new']]
 assert np.array_equal(a['u'],b['u'])
 rp[mo]={k:float(max(abs(b[k]-a[k]))) for k in ['x','T','recoil','kappa_u','stock_sum']}
 rp[mo]['dtau']=float(np.trapezoid(b['kappa_u']-a['kappa_u'],a['u']))
audit=np.asarray(ast.literal_eval((Q/'REC_OWNER_AUDIT.txt').read_text()))
assert audit.shape==(16,8) and np.max(audit[:,0])<1e-12
assert (Q/'REC_OWNER_AUDIT.txt').read_bytes()==(Q/'REC_OWNER_AUDIT_INTEGRATED.txt').read_bytes()
vis={}
for p in sorted(Q.glob('REI_visibility*.csv')):
 a=data(p);r=ast.literal_eval(p.with_suffix('.log').read_text().split('RECEIVER ')[1]);assert max(abs(x) for x in r[:4])<1e-12
 vis[p.stem]=dict(audit=r,peak_delta_g=float(max(abs(a['dg']))),rows=len(a))
assert len(vis)==5
mode={}
for p in sorted(Q.glob('MODE*.csv')):
 a=data(p);assert finite(a) and int(p.with_suffix('.exit').read_text())==0 and len(a)==3
 mode[p.stem]={k:a[k].tolist() for k in a.dtype.names}
assert len(mode)==10
pairs={}
for pre in ['MODE_','MODE_FINE_']:
 for x,y in [('REI_ZERO','REI_PLUS'),('REC_CANONICAL','REC_FINITE20')]:
  a,b=mode[pre+x],mode[pre+y]
  pairs[pre+x+'__'+y]={k:(np.array(b[k])-a[k]).tolist() for k in ['t2','e2','tau','full_t2']}
# Actual source byte identity, vendor modifications restricted to bridge.
src=json.loads((Q/'REC_VENDOR_SOURCE.json').read_text())
changed=[]
for e in src['files']:
 p=W/'rust/bass_rec_owner'/e['path']
 if sha(p)!=e['sha256']:changed.append(e['path'])
assert set(changed)=={'src/lib.rs','src/rec_integrated/autonomous/mod.rs','src/rec_integrated/autonomous/solver.rs'},changed
for e in json.loads((Q/'REI_INPUTS.json').read_text()):assert sha(W/e['data'])==e['sha256']
for k,e in json.loads((Q/'GRAPH_DELTA.json').read_text()).items():
 m=k.split('_')[0];d=W/'rust/bass_rec_owner/data/rec_autonomous'
 assert sha(d/f'graph{m}.bin')==e['base_sha256']
 assert sha(d/f'bass_delta_{k}.bin')==e['delta_sha256']
tests=dict(native=count(Q/'FINAL_NATIVE_TEST2.log'),integrated=count(Q/'FINAL_INTEGRATED_TEST3.log'))
assert tests=={'native':224,'integrated':15}
for f in ['FINAL_NATIVE_TEST2.exit','FINAL_INTEGRATED_TEST3.exit']:assert (Q/f).read_text().strip()=='0'
r=dict(axial=ax,gauge_max=gmax.tolist(),separate_max=smax.tolist(),native_gauge=ga,rec=rec,rec_pairs=rp,rec_reference_max=np.max(abs(audit),axis=0).tolist(),rei_visibility=vis,modes=mode,mode_pairs=pairs,tests=tests,vendor_modified=changed)
(Q/'RESULTS.json').write_text(json.dumps(r,indent=2,allow_nan=False)+'\n')
print('VERIFIED',len(ax),'axial runs',len(ga),'gauge experiments',len(rec),'REC trajectories',len(mode),'native physical probes',tests)
print('REC PAIRS',json.dumps(rp))
print('REI',vis['REI_visibility_N1'])
print('MODE PAIRS',json.dumps(pairs))
