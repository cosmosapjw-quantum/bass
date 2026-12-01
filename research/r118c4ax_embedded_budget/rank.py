from pathlib import Path
import numpy as np,json,math,hashlib
from scipy.constants import c
from mathcore import envelope
from moments import priority
D=Path(__file__).resolve().parent;AU=D.parent/'r118c4aw_proxy_calibration';W0=D.parent/'r118c4ao_coarse_dual';A=D.parent/'r118c4am_signed_pairs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def parent(a,n,i):
 t=a[f'ptr{n}'];sl=slice(t[i],t[i+1]);return a[f'edges{n}'][sl],a[f'values{n}'][sl],a[f'parentE{n}'][i]
def weight(a,n,name,folder):
 z=np.load(folder/f'WEIGHT_{n}.npz');ww=z['W_hold'] if name=='state1329' else z['W'][int(np.flatnonzero(z['state_names']==name)[0])]
 N=len(a[f'x{n}']);out=np.zeros(N*N)
 den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
 out[z['edge_i']*N+z['edge_j']]=ww/den
 return out
def con(v,w):return math.fsum(v[1]*w[v[0]])
def main():
 pooldir=D/'pools';pooldir.mkdir(exist_ok=False);rows=[];ratios=read(D/'THEORY_CHECK.json')['ratios']
 for p in sorted((AU/'pools').glob('*.json')):
  prev=read(p);st=prev['state'];name=st['name'];path=W0 if name=='state1329' else A
  aa=dict(np.load(path/'angular'/name/'EVENT.npz'));jj=dict(np.load(path/'joint'/name/'EVENT.npz'))
  assert all(np.array_equal(aa[k],jj[k]) for k in ['pairs','nu0','dnu','z0','temperature','neutral','x8','x16'])
  exc=set(prev['excluded']+prev['indices']);assert len(exc)==14
  weights={n:weight(jj,n,name,AU/'final_dual') for n in [8,16]};rr=[]
  for i,(a,b) in enumerate(jj['pairs']):
   if i in exc:continue
   family='same' if a==b else 'wing' if b>=17 else 'core'
   per={}
   for n in [8,16]:
    ai,av,_=parent(aa,n,i);bi,bv,_=parent(jj,n,i);v,g=envelope(weights[n],av,ai,bv,bi)
    assert abs(v)<=g*(1+1e-13)+1e-300
    per[str(n)]=dict(signed=v,edge_abs=g)
   rr.append(dict(index=int(i),pair=[int(a),int(b)],family=family,mesh=per,score=max(abs(v['signed']) for v in per.values())))
  assert len(rr)==445
  elig=sorted([x for x in rr if x['family']=='wing'],key=lambda r:(-r['score'],r['index']))
  for v in rr:v['calibrated_score']=priority([q['signed'] for q in v['mesh'].values()],ratios[v['family']])
  # Exclude same-cell order15 expense only at state0 if necessary; here choose among all families.
  pick=[min(rr,key=lambda r:(-r['calibrated_score'],r['index']))];sel=[v['index'] for v in pick]
  (pooldir/(name+'.json')).write_text(json.dumps(dict(state=st,indices=sel,excluded=sorted(exc)),indent=2))
  budgets=[]
  for n in ['8','16']:
   for fam in ['all','wing','core','same']:
    v=[x for x in rr if fam=='all' or x['family']==fam]
    P=math.fsum(x['mesh'][n]['signed'] for x in v);G=math.fsum(abs(x['mesh'][n]['signed']) for x in v);E=math.fsum(x['mesh'][n]['edge_abs'] for x in v)
    assert abs(P)<=G*(1+1e-13) and G<=E*(1+1e-13)
    left=[x for x in v if x['index'] not in sel];L=math.fsum(abs(x['mesh'][n]['signed']) for x in left)
    budgets.append(dict(n=int(n),family=fam,parents=len(v),signed=P,parent_abs=G,edge_abs=E,remaining_parent_abs=L,covered_fraction=(G-L)/G if G else 0.))
   top=[]
   for k in [2,4,8,16,32,64,128,len(elig)]:
    top.append(dict(k=k,parent_abs=math.fsum(abs(v['mesh'][n]['signed']) for v in elig[:k])))
   budgets.append(dict(n=int(n),family='wing_top',rows=top))
  rows.append(dict(state=st,selected=pick,eligible=len(elig),excluded=sorted(exc),budgets=budgets,ranking=rr))
 (D/'RANKING.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
 print([(r['state']['name'],[v['index'] for v in r['selected']],r['eligible']) for r in rows],flush=True)
if __name__=='__main__':main()
