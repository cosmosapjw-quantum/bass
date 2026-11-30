from pathlib import Path
import numpy as np,math,json,sys,hashlib
from scipy.constants import c
D=Path(__file__).resolve().parent;P=D.parent/'r118c4ar_reference_audit';Q=D.parent/'r118c4ap_nested_rule';A=D.parent/'r118c4am_signed_pairs';W=D.parent/'r118c4ao_coarse_dual'
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def old(name,lane):return (W if name=='state1329' else A)/lane/name/'EVENT.npz'
def parent(a,n,i):
 t=a[f'ptr{n}'];s=slice(t[i],t[i+1]);return a[f'edges{n}'][s],a[f'values{n}'][s],a[f'parentE{n}'][i]
def bp(a,n,i,lane='hi'):return a[f'{lane}_{i}_{n}_edges'],a[f'{lane}_{i}_{n}_values'],a[f'{lane}_{i}_{n}_E']
def con(v,w):return math.fsum(v[1]*w[v[0]])
def pools():
 (D/'pools').mkdir()
 for p in sorted((P/'pools').glob('*.json')):
  prior=load(p);name=prior['state']['name'];z=np.load(Q/'nested'/name/'NESTED.npz');oldids=set(prior['indices']);a=np.load(old(name,'angular'));ids=z['indices'];pairs=z['pairs']
  i0=next(int(i) for i,j in zip(ids,pairs) if i not in oldids and j[0]<j[1]<17)
  i1=next(int(i) for i,j in zip(ids,pairs) if i not in oldids and j[1]>=17)
  i2=int(np.flatnonzero((a['pairs']==[8,8]).all(1))[0]);sel=[i0,i1,i2];assert i2==450 and not set(sel)&oldids
  put(D/'pools'/p.name,dict(indices=sel,pairs=a['pairs'][sel].tolist(),families=['core','wing','central'],state=prior['state'],prior_pool_sha=sha(p),coarse_sha=sha(old(name,'angular'))))
 p=load(D/'pools/state1329.json');p.update(indices=[450],pairs=[[8,8]],families=['central']);put(D/'CENTRAL_POOL.json',p)
def main():
 arr={};rows=[];val=[];work=[];outdir=D/'rebase';outdir.mkdir()
 for p in sorted((D/'pools').glob('*.json')):
  pool=load(p);name=pool['state']['name'];a=dict(np.load(old(name,'joint')));co=dict(np.load(old(name,'angular')));b=dict(np.load(P/'angular2'/name/'REFERENCE.npz'));z=dict(np.load(D/'base'/name/'REFERENCE.npz'))
  ids=z['indices'];assert np.array_equal(ids,pool['indices']) and np.array_equal(a['pairs'][ids],z['pairs']);bb={int(i):k for k,i in enumerate(b['indices'])};zz={int(i):k for k,i in enumerate(ids)};assert not set(bb)&set(zz)
  assert all(np.array_equal(a[k],v[k]) for v in [b,z] for k in ['nu0','dnu','z0','temperature','neutral'])
  result={};work.append(dict(state=name,work=z['work'].sum(0).tolist()))
  for n in [8,16]:
   N=len(a[f'x{n}']);flat=np.zeros(N*N);E=np.zeros(N)
   for i in range(len(a['pairs'])):
    ed,v,ee=bp(z,n,zz[i]) if i in zz else bp(b,n,bb[i]) if i in bb else parent(a,n,i);flat[ed]+=v;E+=ee
   S=flat.reshape(N,N);S=-(S+S.T);np.fill_diagonal(S,-S.sum(1));x=a[f'x{n}'];assert np.linalg.norm(x@S-E)<2e-9*max(np.linalg.norm(E),1e-300)
   result.update({f'x{n}':x,f'S{n}':S,f'E{n}':E})
   if name!='state1329':arr.update({f'{name}_{n}_L':S,f'{name}_{n}_x':x})
   wt=np.load(W/f'WEIGHT_{n}.npz');ww=wt['W_hold'] if name=='state1329' else wt['W'][int(np.flatnonzero(wt['state_names']==name)[0])];w=np.zeros(N*N);den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral']);ii,jj=wt['edge_i'],wt['edge_j'];w[ii*N+jj]=ww/den
   for k,i in enumerate(ids):
    old0=con(parent(a,n,i),w);c0=con(parent(co,n,i),w);h=con(bp(z,n,k),w);l=con(bp(z,n,k,'lo'),w)
    v=dict(state=name,n=n,parent=int(i),pair=z['pairs'][k].tolist(),family=pool['families'][k],old_joint=old0,coarse=c0,hi=h,lo=l,ref_delta=h-old0,embed=h-l)
    if name=='state1329' and i==450:
     for lane in ['frequency15','tail12','angular2_tail12']:
      d=dict(np.load(D/lane/'REFERENCE.npz'));assert d['indices'].tolist()==[450];v[lane]=con(bp(d,n,0),w);v[lane+'_lo']=con(bp(d,n,0,'lo'),w)
    val.append(v)
   prev=np.load(P/'rebase'/name/'EVENT.npz');delta=math.fsum(-(S[ii,jj]-prev[f'S{n}'][ii,jj])*w[ii*N+jj]);assert abs(delta-math.fsum(v['ref_delta'] for v in val if v['state']==name and v['n']==n))<1e-15
  result.update({k:a[k] for k in ['nu0','dnu','z0','temperature','neutral','pairs']})
  for k in ['mass','m2']:
   v=a[k].copy()
   for i,j in bb.items():v[i]=b[f'hi_{j}_{k}']
   for i,j in zz.items():v[i]=z[f'hi_{j}_{k}']
   result[k]=v
  (outdir/name).mkdir();np.savez_compressed(outdir/name/'EVENT.npz',**result);rows.append(dict(state=name,replaced=sorted(set(bb)|set(zz)),new=ids.tolist(),mixed_sha=sha(outdir/name/'EVENT.npz'),prior_joint_sha=sha(old(name,'joint')),prior_rebase_sha=sha(P/'rebase'/name/'EVENT.npz'),raw_sha=sha(D/'base'/name/'REFERENCE.npz')))
 np.savez_compressed(outdir/'LIFTED.npz',**arr);put(D/'REFERENCE.json',dict(rows=rows,work=work,validation=val,lift_sha=sha(outdir/'LIFTED.npz'),scope='six fixed parent blocks per source from C4AR and C4AS; not complete joint reference; holdout frequency/angle/cutoff separated'))
if __name__=='__main__':{'pool':pools,'assemble':main}[sys.argv[1]]()
