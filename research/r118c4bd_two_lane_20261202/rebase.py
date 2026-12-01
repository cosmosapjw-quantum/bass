"""Replace only selected positive parent contributions; retain native calibration."""
import json, numpy as np
from pathlib import Path
D=Path(__file__).resolve().parent
B=Path.home()/'worktrees/bass-r109-native-20261124/research'
P=Path.home()/'worktrees/bass-rust-integrated-20261202/research/bass_rust_integrated_20261202/parents'
rows=[]
for path in sorted(D.glob('parents/state[0-9]*.json')):
 if path.stem.endswith('_receipt'): continue
 name=path.stem
 base=np.load(B/'r118c4bc_live_graph/rebase'/name/'EVENT.npz')
 j=np.load(B/('r118c4ao_coarse_dual' if name=='state1329' else 'r118c4am_signed_pairs')/'joint'/name/'EVENT.npz')
 q={k:base[k].copy() for k in base.files}
 old=np.load(P/name/'REFERENCE.npz');new=np.load(D/'parents'/name/'REFERENCE.npz')
 for tag,ref,plan in [('old',old,P/(name+'.json')),('new',new,path)]:
  ids=json.loads(plan.read_text())['indices'];assert list(ref['indices'])==ids
  for z,i in enumerate(ids):
   q['mass'][i]=ref[f'hi_{z}_mass'];q['m2'][i]=ref[f'hi_{z}_m2']
  for n in [8,16]:
   key=f'S{n}';x=q[f'x{n}'];N=len(x)
   a=-np.triu(q[key],1).copy();a=a.reshape(-1);target=q[f'E{n}'].copy()
   for z,i in enumerate(ids):
    sl=slice(j[f'ptr{n}'][i],j[f'ptr{n}'][i+1])
    np.add.at(a,j[f'edges{n}'][sl],-j[f'values{n}'][sl])
    np.add.at(a,ref[f'hi_{z}_{n}_edges'],ref[f'hi_{z}_{n}_values'])
    target+=ref[f'hi_{z}_{n}_E']-j[f'parentE{n}'][i]
   mn=float(a.min());mx=float(a.max());assert mn>=-1e-13*mx,(name,n,mn,mx)
   clamped=float(-a[a<0].sum());a=np.maximum(a,0.).reshape(N,N)
   S=-(a+a.T);np.fill_diagonal(S,-S.sum(axis=1))
   E=x@S
   er=float(np.linalg.norm(E-target)/max(np.linalg.norm(target),1e-300));m2er=float(abs(E@x-q['m2'].sum())/max(abs(q['m2'].sum()),1e-300));assert er<2e-9 and m2er<2e-9,(name,n,er,m2er)
   q[key]=S;q[f'E{n}']=E
   rows.append(dict(state=name,tag=tag,n=n,ids=ids,clamp=clamped,rowsum=float(np.max(abs(S.sum(axis=1)))),m2=float(E@x),energy_relative=er,m2_relative=m2er,min_edge=float(a.min())))
  out=D/('graphs_'+tag)/name;out.mkdir(parents=True,exist_ok=True)
  np.savez_compressed(out/'EVENT.npz',**q)
(D/'REBASE.json').write_text(json.dumps(rows,indent=2)+'\n')
