import hashlib,json,numpy as np
from pathlib import Path
D=Path(__file__).parent;B=Path.home()/'worktrees/bass-r109-native-20261124/research'
from scipy.constants import c
rows=[]
for p in sorted((D/'parents').glob('state[0-9]*.json')):
 if p.stem.endswith('_receipt'):continue
 name=p.stem;plan=json.loads(p.read_text());ref=np.load(D/'parents'/name/'REFERENCE.npz');j=np.load(B/('r118c4ao_coarse_dual' if name=='state1329' else 'r118c4am_signed_pairs')/'joint'/name/'EVENT.npz')
 old=np.load(D/'graphs_old'/name/'EVENT.npz');new=np.load(D/'graphs_new'/name/'EVENT.npz')
 assert len(plan['excluded'])==21 and len(plan['indices'])==3 and not set(plan['indices'])&set(plan['excluded'])
 assert np.array_equal(ref['indices'],plan['indices']) and np.array_equal(ref['pairs'],j['pairs'][plan['indices']])
 for k in ['nu0','dnu','z0','temperature','neutral']:
  assert np.array_equal(ref[k],j[k]) and np.array_equal(old[k],new[k]) and np.array_equal(new[k],j[k])
 den=float(j['z0'])*8*np.pi*float(j['nu0'])**2*float(j['dnu'])/c**3*float(j['neutral'])
 for n in [8,16]:
  x=new[f'x{n}'];N=len(x);S=new[f'S{n}'];assert np.array_equal(S,S.T) and np.min(np.diag(S))>=0 and np.max(np.triu(S,1))<=0
  assert np.linalg.norm(x@S-new[f'E{n}'])/np.linalg.norm(new[f'E{n}'])<2e-9
  w0=np.load(B/'r118c4bc_live_graph/final_dual'/f'WEIGHT_{n}.npz');w=np.zeros(N*N)
  v=w0['W_hold'] if name=='state1329' else w0['W'][np.flatnonzero(w0['state_names']==name)[0]]
  w[w0['edge_i']*N+w0['edge_j']]=v/den
  for k,idx in enumerate(plan['indices']):
   e=np.union1d(ref[f'hi_{k}_{n}_edges'],ref[f'lo_{k}_{n}_edges']);d=np.zeros(len(e))
   np.add.at(d,np.searchsorted(e,ref[f'hi_{k}_{n}_edges']),ref[f'hi_{k}_{n}_values']);np.add.at(d,np.searchsorted(e,ref[f'lo_{k}_{n}_edges']),-ref[f'lo_{k}_{n}_values'])
   z=d*w[e];rows.append(dict(state=name,parent=idx,mesh=n,embedded_signed=float(z.sum()),embedded_gross=float(abs(z).sum())))
for p in D.glob('LIVE*.json'):
 j=json.loads(p.read_text());a=np.load(p.with_suffix('.npz'));assert hashlib.sha256(p.with_suffix('.npz').read_bytes()).hexdigest()==j['raw_sha']
 assert len(a['x'])==j['accepted']+1 and np.isfinite(a['dy']).all() and min(v['min_stock'] for v in j['rows'])>0
 for v in j['rows']:
  assert abs(v['gas_residual'])<1e-13 and abs(v['thermal']['Rtheta'])<5e-12
o=dict(calibrated_parent_mesh_pairs=len(rows),max_embedded_gross=max(v['embedded_gross'] for v in rows),embedded_sum_gross=sum(v['embedded_gross'] for v in rows),rows=rows,live_archives_verified=len(list(D.glob('LIVE*.json'))))
(D/'C9_AUDIT.json').write_text(json.dumps(o,indent=2)+'\n');print({k:v for k,v in o.items() if k!='rows'})
