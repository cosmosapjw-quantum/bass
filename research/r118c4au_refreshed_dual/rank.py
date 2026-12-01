from pathlib import Path
import numpy as np,json,math,hashlib
from scipy.constants import c
D=Path(__file__).resolve().parent;AT=D.parent/'r118c4at_wing_budget';W0=D.parent/'r118c4ao_coarse_dual';A=D.parent/'r118c4am_signed_pairs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def parent(a,n,i):
 t=a[f'ptr{n}'];sl=slice(t[i],t[i+1]);return a[f'edges{n}'][sl],a[f'values{n}'][sl],a[f'parentE{n}'][i]
def weight(a,n,name,folder):
 z=np.load(folder/f'WEIGHT_{n}.npz')
 ww=z['W_hold'] if name=='state1329' else z['W'][int(np.flatnonzero(z['state_names']==name)[0])]
 N=len(a[f'x{n}']);out=np.zeros(N*N)
 den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
 out[z['edge_i']*N+z['edge_j']]=ww/den
 return out
def con(v,w):return math.fsum(v[1]*w[v[0]])
def main():
 pooldir=D/'pools';pooldir.mkdir(exist_ok=False)
 rows=[]
 for p in sorted((AT/'pools').glob('*.json')):
  prev=read(p);st=prev['state'];name=st['name'];path=W0 if name=='state1329' else A
  aa=np.load(path/'angular'/name/'EVENT.npz');jj=np.load(path/'joint'/name/'EVENT.npz')
  assert np.array_equal(aa['pairs'],jj['pairs'])
  prior=next(v for v in read(AT/'SELECTION.json') if v['state']['name']==name)
  exc=set(prior['excluded']+prior['indices']);assert len(exc)==8
  eligible=[i for i,(a,b) in enumerate(jj['pairs']) if i not in exc and a<b and b>=17]
  rr=[]
  weights={(fld,n):weight(jj,n,name,folder) for fld,folder in [('old',W0),('new',D)] for n in (8,16)}
  for i in eligible:
   dd={}
   for fld,folder in [('old',W0),('new',D)]:
    dd[fld]=[con(parent(jj,n,i),weight(jj,n,name,folder))-con(parent(aa,n,i),weight(aa,n,name,folder)) for n in (8,16)]
   rr.append(dict(index=int(i),pair=jj['pairs'][i].tolist(),old=dd['old'],new=dd['new'],score=max(abs(x) for x in dd['new']),old_score=max(abs(x) for x in dd['old'])))
  rr.sort(key=lambda r:(-r['score'],r['index']));old=sorted(rr,key=lambda r:(-r['old_score'],r['index']))
  pick=rr[0];(pooldir/(name+'.json')).write_text(json.dumps(dict(state=st,indices=[pick['index']],excluded=sorted(exc)),indent=2))
  rows.append(dict(state=st,selected=pick,old_best=old[0],old_top10=[v['index'] for v in old[:10]],new_top10=[v['index'] for v in rr[:10]],eligible=len(rr),ranking=rr))
 (D/'RANKING.json').write_text(json.dumps(rows,indent=2))
 print([(v['state']['name'],v['selected']['index'],v['old_best']['index'],v['eligible']) for v in rows],flush=True)
if __name__=='__main__':main()
