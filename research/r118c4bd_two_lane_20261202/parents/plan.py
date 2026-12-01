import json,numpy as np,sys
from pathlib import Path
from scipy.constants import c
D=Path(__file__).resolve().parent;B=Path(sys.argv[1]);P=B/'research/r118c4bc_live_graph'
old=json.loads((P/'RANKING.json').read_text())
weights={n:np.load(P/'final_dual'/f'WEIGHT_{n}.npz') for n in [8,16]}
for row in old:
 st=row['state'];name=st['name'];p=P/'pools'/f'{name}.json';pool=json.loads(p.read_text());ex=set(pool['excluded']+pool['indices']);ex.update(json.loads((Path.home()/'worktrees/bass-rust-integrated-20261202/research/bass_rust_integrated_20261202/parents'/f'{name}.json').read_text())['indices']);assert len(ex)==21
 base=B/'research'/('r118c4ao_coarse_dual' if name=='state1329' else 'r118c4am_signed_pairs')
 a=np.load(base/'angular'/name/'EVENT.npz');b=np.load(base/'joint'/name/'EVENT.npz')
 den=float(b['z0'])*8*np.pi*float(b['nu0'])**2*float(b['dnu'])/c**3*float(b['neutral'])
 w={}
 for n,z in weights.items():
  N=len(b[f'x{n}']);w[n]=np.zeros(N*N);v=z['W_hold'] if name=='state1329' else z['W'][np.flatnonzero(z['state_names']==name)[0]]
  w[n][z['edge_i']*N+z['edge_j']]=v/den
 scores=[]
 for i,(j,k) in enumerate(b['pairs']):
  if i in ex:continue
  fam='same' if j==k else 'wing' if k>=17 else 'core'
  g=[];s=[]
  for n in [8,16]:
   def read(z):
    t=z[f'ptr{n}']; sl=slice(t[i],t[i+1]);return z[f'edges{n}'][sl],z[f'values{n}'][sl]
   ae,av=read(a);be,bv=read(b);idx=np.union1d(ae,be)
   d=np.zeros(len(idx));d[np.searchsorted(idx,be)]+=bv;d[np.searchsorted(idx,ae)]-=av
   x=d*w[n][idx];g.append(float(abs(x).sum()));s.append(float(x.sum()))
  scores.append(dict(index=i,pair=[int(j),int(k)],family=fam,gross=g,signed=s,score=max(g)))
 picks=[max((v for v in scores if v['family']==f),key=lambda v:v['score']) for f in ['core','wing','same']]
 out=dict(state=st,indices=[v['index'] for v in picks],excluded=sorted(ex),ranking=picks,all_unrefined=len(scores))
 (D/(name+'.json')).write_text(json.dumps(out,indent=2)+'\n')
 print(name,out['indices'],flush=True)
