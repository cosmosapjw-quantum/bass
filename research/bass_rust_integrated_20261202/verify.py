"""Numerical archive audit. Python optional, never needed by Rust execution."""
from pathlib import Path
import hashlib,json,ast,re,math,numpy as np
D=Path(__file__).resolve().parent;C=D.parents[1]/'rust/bass_integrated';S=D/'scalar'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rd(p):return json.loads(p.read_text())
def rel(a,b):return float(np.linalg.norm(a-b)/np.linalg.norm(b))
for name,z in rd(D/'GRAPH_INPUT.json').items():assert sha(C/'data'/name)==z['sha'] and (C/'data'/name).stat().st_size==z['bytes']
z=rd(D/'SCALAR_INPUT.json')
assert sha(C/'data/opacity.bin')==z['opacity_sha'] and sha(C/'data/los.bin')==z['los_sha']
for name in ['state0','state886','state1329','state1773']:
 p=D/'parents'/name;z=rd(p/'REFERENCE.json');a=np.load(p/'REFERENCE.npz');assert z['sha']==sha(p/'REFERENCE.npz') and len(a['indices'])==3
 for k in a.files:assert np.isfinite(a[k]).all()
exits=list(D.glob('*.exit'))+list(S.glob('*.exit'));assert all(p.read_text().strip()=='0' for p in exits)
r={float(v['k']):v for v in rd(D/'SCALAR_REFERENCE.json')};scalar={}
def logs(p):
 t=p.read_text();return np.array(ast.literal_eval(re.search(r'LOS,(\[.*\])',t).group(1))),{k:int(v) for k,v in re.findall(r'(steps|reject|factors|core_flops|tail_flops|rhs): (\d+)',t)},float(re.search(r'max_res: ([^ }]+)',t).group(1))
for p in sorted(S.glob('*.exit')):
 n=p.stem;k=float(n.split('_')[0][1:]);t,w,res=logs(p.with_suffix('.log'));a=np.genfromtxt(p.with_suffix('.csv'),names=True,delimiter=',');ref=np.genfromtxt(S/f'ref_k{k:g}.csv',names=True,delimiter=',');assert len(a)==1201 and len(ref)==1201;assert np.array_equal(a['u'],ref['u']) or np.max(abs(a['u']-ref['u']))<1e-14
 assert all(np.isfinite(a[k]).all() for k in a.dtype.names) and np.isfinite(t).all() and res<2e-6
 f=S/f'k{k:g}_L32_O0_S0_E2e-12_D0_I1.log';t0,_,_=logs(f);scalar[n]=dict(los=t.tolist(),relative_los_bdf=rel(t,r[k]['los']),relative_los_l32fine=rel(t,t0),relative_phi_bdf=rel(a['phi'],ref['phi']),relative_pi_bdf=rel(a['Pi'],ref['Pi']),work=w,max_stage_residual=res,max_gauss=float(a['ham_max'][-1]),sha=sha(p.with_suffix('.csv')))
assert len(scalar)==66
for v in r.values():assert sha(S/f"ref_k{v['k']:g}.csv")==v['sha']
gs={};parent=[]
for n in [8,16]:
 for l in (D/f'RESONANCE_{n}.csv').read_text().splitlines():
  q=l.split(',')
  if q[0]=='graph':
   v=list(map(float,q[3:]));assert v[1]<2e-9 and v[2]<2e-9;gs[f'{n}_{q[2]}']=v
  else:parent.append(dict(mesh=n,state=int(q[2]),parent=int(q[3]),signed=float(q[4]),gross=float(q[5]),embedded=float(q[6]),embedded_gross=float(q[7])))
assert len(gs)==8 and len(parent)==24
live={}
for name in ['canonical','finite20']:
 lines=[l.split(',') for l in (D/f'RESONANCE_{name}.csv').read_text().splitlines()];a=np.array([list(map(float,l[3:])) for l in lines if l[0]=='step']);t=list(map(float,lines[-1][2:]));assert len(a)==(13 if name=='canonical' else 16)
 assert np.isfinite(a).all() and np.max(a[:,0])<1e-10 and np.max(a[:,2])<1e-7 and t[-1]<1e-10 and t[-2]<1e-16
 live[name]=dict(steps=len(a),max_old_relative=float(np.max(a[:,0])),max_change=float(np.max(a[:,1])),max_stage_residual=float(np.max(a[:,2])),max_woodbury_dense_before_refinement=float(np.max(a[:,3])),old_recoil=t[0],new_recoil=t[1],stable_direct=t[2],mixed=t[3],tangent=t[4],mixed_abs_defect=t[5],dual_residual=t[6])
geom={}
for p in sorted(D.glob('GEOM_N*.log')):
 t=p.read_text();v={k:float(x) for k,x in re.findall(r'(gauss|area|det|min_screen|coll)=([^ ]+)',t.splitlines()[0])};v['sky']={int(l.split()[1]):ast.literal_eval(l[l.index('['):]) for l in t.splitlines()[1:]};assert v['area']<1e-9 and v['det']<1e-9 and v['min_screen']>0. and v['coll']<1e-10;geom[p.stem]=v
assert len(geom)==18
lie=np.loadtxt(D/'GEOM_lie.csv',delimiter=',',usecols=(1,2,3,4,5));assert len(lie)==12 and np.max(lie[:,3])<1e-8
tilt={}
for p in sorted(D.glob('TILT_*.csv')):
 a=np.loadtxt(p,delimiter=',');assert a.shape==(2,11) and np.isfinite(a).all() and np.min(a[:,7])>0.;tilt[p.stem]=a.tolist()
mem=np.loadtxt(D/'MEMORY.csv',delimiter=',');win=np.loadtxt(D/'MEMORY_WINDOW.csv',delimiter=',');assert np.isfinite(mem).all() and np.max(mem[:,2])<1e-12 and np.max(win[win[:,1]==128,2])<1e-12
assert "9 passed; 0 failed" in (D/'TEST.log').read_text()
j=dict(scalar=scalar,graphs=gs,parent=parent,live=live,geometry=geom,lie=lie.tolist(),tilted=tilt,memory=mem.tolist(),memory_window=win.tolist(),tests=9,successful_exits=len(exits),scope="finite numerical evidence, not production admission")
(D/'RESULT.json').write_text(json.dumps(j,indent=2,allow_nan=False)+'\n')
print('successful_exits',len(exits),'scalar',len(scalar),'graphs',len(gs),'parent_mesh_pairs',len(parent),'geometry',len(geom),'tilt',len(tilt))
print('max_graph_energy',max(v[1] for v in gs.values()),'max_graph_m2',max(v[2] for v in gs.values()))
print('max_parent_embedded_gross',max(x['embedded_gross'] for x in parent))
print('live',json.dumps(live))
print('max_stage',max(x['max_stage_residual'] for x in scalar.values()))
for k in r:
 p=f'k{k:g}_';a=scalar[p+'L32_O0_S0_E2e-12_D0_I1'];b=scalar[p+'L64_O0_S0_E2e-12_D0_I1'];full=scalar[p+'L32_O0_S0_E2e-10_D0_I1'];q=scalar[p+'L32_O2_S0.03_E2e-10_D1_I1'];w=lambda x:x['work']['core_flops']+x['work']['tail_flops']
 print(k,'fine_bdf',a['relative_los_bdf'],'fine_L64',b['relative_los_l32fine'],'O1D0',scalar[p+'L32_O1_S0.03_E2e-10_D0_I1']['relative_los_l32fine'],'O1D1',scalar[p+'L32_O1_S0.03_E2e-10_D1_I1']['relative_los_l32fine'],'O2D0',scalar[p+'L32_O2_S0.03_E2e-10_D0_I1']['relative_los_l32fine'],'O2D1',q['relative_los_l32fine'],'work_proxy_ratio',w(q)/w(full))
print('geometry4096',[(k,v['gauss'],v['coll'],v['sky'][2]) for k,v in geom.items() if '4096' in k])
print('lie_max',np.max(lie[:,3]),'missing_classB',np.max(abs(lie[:,4])))
print('max_memory_exact',np.max(mem[:,2]),'initial_omit',np.min(mem[:,3]),np.max(mem[:,3]),'window64',win[win[:,1]==64,2].tolist())
print('tilt24_200',tilt['TILT_N24_S200'])
print('PASS')
