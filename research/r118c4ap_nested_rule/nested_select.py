"""Pool and final choice use coarse-only weights and nested positive samples. Fine read is validation only."""
from pathlib import Path
import numpy as np,math,json,sys,time,hashlib
from scipy.constants import c
from scipy.stats import spearmanr
D=Path(__file__).resolve().parent;P=D.parent/'r118c4ao_coarse_dual';A=D.parent/'r118c4am_signed_pairs'
sys.path.insert(0,str(D.parent/'r118c4an_robust_pairs'))
from robust import solve,upper
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def read(p):return json.loads(p.read_text())
def states():
 s=read(D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json')['states'][1:];s.append(read(P/'THEORY_CHECK.json')['new_state']);return s
def co(name):return (P if name=='state1329' else A)/'angular'/name/'EVENT.npz'
def weight(name,n,a):
 z=np.load(P/f'WEIGHT_{n}.npz');W=z['W_hold'] if name=='state1329' else z['W'][int(np.flatnonzero(z['state_names']==name)[0])];N=len(z['x']);w=np.zeros(N*N);den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral']);w[z['edge_i']*N+z['edge_j']]=W/den
 return w
def oldc(a,n,w):
 return np.array([math.fsum(v*w[e]) for i in range(len(a['pairs'])) for e,v in [upper(a,n,i)]])
def pools():
 (D/'pools').mkdir()
 for s in states():
  name=s['name'];a=dict(np.load(co(name)));v=[]
  for n in [8,16]:
   d=abs(oldc(a,n,weight(name,n,a)));v.append(d/max(d.max(),1e-300))
  ids=np.argsort(-np.max(v,axis=0),kind='stable')[:64];put(D/'pools'/f'{name}.json',dict(indices=ids.tolist(),coarse_sha=sha(co(name)),criterion='absolute coarse-only dual contraction, max across n8/n16',state=s))
def select():
 rows=[];arr={};p0=D/'nested';outdir=D/'mixed';outdir.mkdir()
 for s in states():
  name=s['name'];a=dict(np.load(co(name)));q=p0/name/'NESTED.npz';b=dict(np.load(q));pool=read(D/'pools'/f'{name}.json');ids=b['indices'];assert np.array_equal(ids,pool['indices']) and np.array_equal(b['pairs'],a['pairs'][ids])
  assert all(np.array_equal(a[k],b[k]) for k in ['nu0','dnu','z0','temperature','neutral'])
  est=[];lowhi={};old={}
  for n in [8,16]:
   w=weight(name,n,a);v=oldc(a,n,w);h=np.array([math.fsum(b[f'hi_{i}_{n}_values']*w[b[f'hi_{i}_{n}_edges']]) for i in range(len(ids))]);l=np.array([math.fsum(b[f'lo_{i}_{n}_values']*w[b[f'lo_{i}_{n}_edges']]) for i in range(len(ids))]);d=h-v[ids];norm=max(abs(math.fsum(d)),1e-3*math.fsum(abs(d)),1e-300);est.append(d/norm);lowhi[n]=h-l;old[n]=d
  ii,r=solve(np.array(est),32);sel=ids[ii];mapping={int(k):int(i) for k,i in zip(sel,ii)}
  result={}
  for n in [8,16]:
   N=len(a[f'x{n}']);flat=np.zeros(N*N);E=np.zeros(N)
   for i in range(len(a['pairs'])):
    if i in mapping:
     j=mapping[i];e=b[f'hi_{j}_{n}_edges'];v=b[f'hi_{j}_{n}_values'];E+=b[f'hi_{j}_{n}_E']
    else:e,v=upper(a,n,i);E+=a[f'parentE{n}'][i]
    flat[e]+=v
   S=flat.reshape(N,N);S=-(S+S.T);np.fill_diagonal(S,-S.sum(1));x=a[f'x{n}'];assert np.linalg.norm(x@S-E)<2e-9*max(np.linalg.norm(E),1e-300)
   result.update({f'x{n}':x,f'S{n}':S,f'E{n}':E})
   if name!='state1329':arr.update({f'{name}_{n}_L':S,f'{name}_{n}_x':x})
   result[f'pilot_{n}']=old[n];result[f'embedded_{n}']=lowhi[n]
  result.update({k:a[k] for k in ['nu0','dnu','z0','temperature','neutral','pairs']})
  for k in ['mass','m2']:
   v=a[k].copy()
   for i,j in mapping.items():v[i]=b[f'hi_{j}_{k}']
   result[k]=v
  (outdir/name).mkdir();np.savez_compressed(outdir/name/'EVENT.npz',**result)
  rows.append(dict(state=name,selected=sel.tolist(),pool=ids.tolist(),pool_selection=r,coarse_sha=sha(co(name)),nested_sha=sha(q),mixed_sha=sha(outdir/name/'EVENT.npz'),work=b['work'].sum(0).tolist()))
 np.savez_compressed(outdir/'LIFTED.npz',**arr);put(D/'SELECTION.json',dict(rows=rows,scope='nested-high correction on 64 coarse-ranked parents, select 32; no fine graph consumed; outside pool not estimated',lift_sha=sha(outdir/'LIFTED.npz')))
def validate():
 j=read(D/'SELECTION.json');rows=[]
 for row in j['rows']:
  name=row['state'];a=dict(np.load(co(name)));f=dict(np.load((P if name=='state1329' else A)/'joint'/name/'EVENT.npz'));b=dict(np.load(D/'nested'/name/'NESTED.npz'));m=dict(np.load(D/'mixed'/name/'EVENT.npz'));assert row['mixed_sha']==sha(D/'mixed'/name/'EVENT.npz')
  ids=np.array(row['pool']);sel=np.array(row['selected']);sel0=np.isin(ids,sel)
  for n in [8,16]:
   w=weight(name,n,a);e=oldc(f,n,w)-oldc(a,n,w);v=m[f'pilot_{n}'];l=m[f'embedded_{n}'];N=len(a[f'x{n}']);ii,jj=np.triu_indices(N,1)
   delta=math.fsum(-(f[f'S{n}'][ii,jj]-m[f'S{n}'][ii,jj])*w[ii*N+jj]);pred=math.fsum(e)-math.fsum(v[sel0]);assert abs(delta-pred)<1e-15
   def corr(x,y):
    v=float(spearmanr(abs(x),abs(y)).statistic);return v if np.isfinite(v) else None
   rows.append(dict(state=name,n=n,full_directional=math.fsum(e),actual_remaining=delta,residual_fraction=abs(delta)/max(abs(math.fsum(e)),1e-300),pool_gross_capture=float(np.sum(abs(e[ids]))/np.sum(abs(e))),high_coarse_sign_agreement=float(np.mean(np.sign(v)==np.sign(e[ids]))),embedded_sign_agreement=float(np.mean(np.sign(l)==np.sign(e[ids]))),high_coarse_rank=corr(v,e[ids]),embedded_rank=corr(l,e[ids]),sample_evaluations=int(row['work'][0]),shared_low=int(row['work'][1]),worker_cpu=row['work'][2],density_cpu=row['work'][3]))
 put(D/'VALIDATION.json',dict(rows=rows,selection_sha=sha(D/'SELECTION.json'),scope='fine-reference directional validation after selection; actual mixed graph uses nested high, not reference fine'))
if __name__=='__main__':{'pool':pools,'select':select,'validate':validate}[sys.argv[1]]()
