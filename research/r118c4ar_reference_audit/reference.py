"""Reference subset locked before comparison; actual new partial reference histories."""
from pathlib import Path
import numpy as np,math,json,sys,hashlib
from scipy.constants import c
D=Path(__file__).resolve().parent;P=D.parent/'r118c4ap_nested_rule';Q=D.parent/'r118c4aq_breakpoint_rule';A=D.parent/'r118c4am_signed_pairs';W=D.parent/'r118c4ao_coarse_dual'
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def old(name,lane):return (W if name=='state1329' else A)/lane/name/'EVENT.npz'
def pools():
 (D/'pools').mkdir()
 for r in load(P/'SELECTION.json')['rows']:
  name=r['state'];z=np.load(P/'nested'/name/'NESTED.npz');pairs=z['pairs'];ids=z['indices'];a=np.load(old(name,'angular'));q=np.load(Q/'breakpoint'/name/'BREAKPOINT.npz')
  p0=next((int(i) for i,j in zip(q['indices'],q['pairs']) if j[1]<17),None)
  if p0 is None:p0=next((int(i) for i,j in zip(ids,pairs) if j[0]<j[1]<17),None)
  if p0 is None:
   # coarse-ranked full parent set, no fine data.
   score=[]
   for n in [8,16]:
    v=np.load(W/f'WEIGHT_{n}.npz');w=v['W_hold'] if name=='state1329' else v['W'][int(np.flatnonzero(v['state_names']==name)[0])];N=len(v['x']);ww=np.zeros(N*N);ww[v['edge_i']*N+v['edge_j']]=w
    h=np.array([abs(math.fsum(x*ww[e])) for i in range(len(a['pairs'])) for e,x,_ in [parent(a,n,i)]])
    score.append(h/max(h.max(),1e-300))
   z0=np.max(score,axis=0);valid=np.flatnonzero((a['pairs'][:,0]<a['pairs'][:,1])&(a['pairs'][:,1]<17));p0=int(valid[np.argmax(z0[valid])])
  p1=next(int(i) for i,j in zip(q['indices'],q['pairs']) if j[1]>=17)
  p2=next((int(i) for i,j in zip(ids,pairs) if j[0]==j[1]),None)
  if p2 is None:
   # rank diagonal by coarse absolute contraction
   vv=np.load(W/'WEIGHT_16.npz');w=vv['W_hold'] if name=='state1329' else vv['W'][int(np.flatnonzero(vv['state_names']==name)[0])];N=len(vv['x']);ww=np.zeros(N*N);ww[vv['edge_i']*N+vv['edge_j']]=w;valid=np.flatnonzero(a['pairs'][:,0]==a['pairs'][:,1]);p2=int(max(valid,key=lambda i:abs(con(parent(a,16,i),ww))))
  p=load(P/'pools'/f'{name}.json');put(D/'pools'/f'{name}.json',dict(indices=[p0,p1,p2],families=['core','wing','same'],pairs=a['pairs'][[p0,p1,p2]].tolist(),state=p['state'],prior_pool_sha=sha(P/'pools'/f'{name}.json'),coarse_sha=sha(old(name,'angular'))))
def parent(a,n,i):
 t=a[f'ptr{n}'];s=slice(t[i],t[i+1]);return a[f'edges{n}'][s],a[f'values{n}'][s],a[f'parentE{n}'][i]
def bp(a,n,i,lane='hi'):return a[f'{lane}_{i}_{n}_edges'],a[f'{lane}_{i}_{n}_values'],a[f'{lane}_{i}_{n}_E']
def con(v,w):return math.fsum(v[1]*w[v[0]])
def main():
 arr={};rows=[];work=[];outdir=D/'rebase';outdir.mkdir();val=[]
 for p in sorted((D/'pools').glob('*.json')):
  pool=load(p);name=pool['state']['name'];a=dict(np.load(old(name,'joint')));co=dict(np.load(old(name,'angular')));z=[dict(np.load(D/f'angular{l}'/name/'REFERENCE.npz')) for l in [1,2]];ids=z[0]['indices'];assert np.array_equal(ids,z[1]['indices']) and np.array_equal(ids,pool['indices']) and np.array_equal(z[0]['pairs'],a['pairs'][ids]);dd={int(i):k for k,i in enumerate(ids)};result={}
  assert all(np.array_equal(a[k],v[k]) for v in z for k in ['nu0','dnu','z0','temperature','neutral'])
  work.append(dict(state=name,angular1=z[0]['work'].sum(0).tolist(),angular2=z[1]['work'].sum(0).tolist()))
  for n in [8,16]:
   N=len(a[f'x{n}']);flat=np.zeros(N*N);E=np.zeros(N)
   for i in range(len(a['pairs'])):
    ed,v,ee=bp(z[1],n,dd[i]) if i in dd else parent(a,n,i);flat[ed]+=v;E+=ee
   S=flat.reshape(N,N);S=-(S+S.T);np.fill_diagonal(S,-S.sum(1));x=a[f'x{n}'];assert np.linalg.norm(x@S-E)<2e-9*max(np.linalg.norm(E),1e-300);assert np.max(S-np.diag(S.diagonal()))<=0
   result.update({f'x{n}':x,f'S{n}':S,f'E{n}':E})
   if name!='state1329':arr.update({f'{name}_{n}_L':S,f'{name}_{n}_x':x})
   wt=np.load(W/f'WEIGHT_{n}.npz');ww=wt['W_hold'] if name=='state1329' else wt['W'][int(np.flatnonzero(wt['state_names']==name)[0])];w=np.zeros(N*N);den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral']);ii,jj=wt['edge_i'],wt['edge_j'];w[ii*N+jj]=ww/den
   for k,i in enumerate(ids):
    old0=con(parent(a,n,i),w);co0=con(parent(co,n,i),w);a1=con(bp(z[0],n,k),w);a2=con(bp(z[1],n,k),w);l1=con(bp(z[0],n,k,'lo'),w);l2=con(bp(z[1],n,k,'lo'),w)
    val.append(dict(state=name,n=n,parent=int(i),pair=a['pairs'][i].tolist(),family=pool['families'][k],coarse=co0,old_joint=old0,ang1_hi=a1,ang2_hi=a2,ang1_lo=l1,ang2_lo=l2,angular_delta=a2-a1,embedded_delta=a2-l2,old_ref_delta=a2-old0))
   direct=math.fsum(-(S[ii,jj]-a[f'S{n}'][ii,jj])*w[ii*N+jj]);assert abs(direct-math.fsum(v['old_ref_delta'] for v in val if v['state']==name and v['n']==n))<1e-15
  result.update({k:a[k] for k in ['nu0','dnu','z0','temperature','neutral','pairs']})
  for k in ['mass','m2']:
   v=a[k].copy()
   for i,j in dd.items():v[i]=z[1][f'hi_{j}_{k}']
   result[k]=v
  (outdir/name).mkdir();np.savez_compressed(outdir/name/'EVENT.npz',**result);rows.append(dict(state=name,replaced=ids.tolist(),mixed_sha=sha(outdir/name/'EVENT.npz'),prior_joint_sha=sha(old(name,'joint')),sources=[sha(D/f'angular{l}'/name/'REFERENCE.npz') for l in [1,2]]))
 np.savez_compressed(outdir/'LIFTED.npz',**arr);put(D/'REFERENCE.json',dict(rows=rows,work=work,validation=val,lift_sha=sha(outdir/'LIFTED.npz'),scope='partial rebase only, three preselected blocks per source; remaining archived joint unchanged; same angular measure and fixed y cutoff; not full continuum reference'))
if __name__=='__main__':{'pool':pools,'assemble':main}[sys.argv[1]]()
