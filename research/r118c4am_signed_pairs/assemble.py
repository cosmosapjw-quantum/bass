"""Exact native-parent decomposition and signed selection, no approximate parent support ownership."""
from pathlib import Path
import numpy as np,json,hashlib,math
from scipy.constants import c
from scipy.stats import spearmanr
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ak_angular_goal';A=D.parent/'r118c4al_adjoint_frequency'
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def upper(p,n,i):
 ptr=p[f'ptr{n}'];sl=slice(ptr[i],ptr[i+1]);return p[f'edges{n}'][sl],p[f'values{n}'][sl]
def mixed(p,q,n,ids):
 N=len(p[f'x{n}']);a=np.zeros(N*N);ids=set(ids)
 for i in range(len(p['pairs'])):
  e,v=upper(q if i in ids else p,n,i);a[e]+=v
 a=a.reshape(N,N);a=-(a+a.T);np.fill_diagonal(a,-a.sum(1));return a
def choose(v,k):
 """Minimize finite signed residual greedily, exactly k unique parent choices."""
 v=np.asarray(v,float);assert np.isfinite(v).all() and 0<k<=len(v)
 r=math.fsum(v);ids=[]
 for _ in range(k):
  d=np.abs(r-v);d[ids]=np.inf;i=int(np.argmin(d));ids.append(i);r=math.fsum(v[j] for j in range(len(v)) if j not in ids)
 return np.array(ids,int)
def rankcorr(x,y):
 r=spearmanr(x,y).statistic
 return float(r) if np.isfinite(r) else None
def main():
 states=load(D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json')['states'][1:]
 arr={};detail=[];sel={};rows=[];native={};mixed_events={v['name']:{} for v in states}
 for n in [8,16]:
  w=np.load(D/f'WEIGHT_{n}.npz');x=w['x'];N=len(x);ii=w['edge_i'];jj=w['edge_j'];W=w['W'];assert len(x)==35*n+1
  for st in states:
   name=st['name'];a,b=[dict(np.load(D/l/name/'EVENT.npz')) for l in ['angular','joint']]
   p0,p1=[np.load(Y/l/name/'EVENT.npz') for l in ['angular','joint']]
   for p,q in [(a,p0),(b,p1)]:
    for k in ['pairs','mass','m2',f'x{n}',f'S{n}',f'E{n}','nu0','dnu','z0','temperature','neutral']:
     assert np.array_equal(p[k],q[k]),(n,name,k)
   pairs=a['pairs'];assert len(pairs)==459 and np.array_equal(pairs,b['pairs'])
   for p,ids in [(a,[]),(b,range(len(pairs)))]:
    v=mixed(a,b,n,ids);assert np.array_equal(v,p[f'S{n}']), (name,n,np.max(abs(v-p[f'S{n}'])))
   den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
   q=int(np.flatnonzero(w['state_names']==name)[0]);wt=np.zeros(N*N);wt[ii*N+jj]=W[q]/den
   eta=[];gross=[]
   for i in range(len(pairs)):
    e0,v0=upper(a,n,i);e1,v1=upper(b,n,i)
    eta.append(math.fsum(v1*wt[e1])-math.fsum(v0*wt[e0]))
    u,ia,ib=np.intersect1d(e0,e1,return_indices=True);g=math.fsum(abs((v1[ib]-v0[ia])*wt[u]))+math.fsum(abs(v0[~np.isin(e0,u)]*wt[e0[~np.isin(e0,u)]]))+math.fsum(abs(v1[~np.isin(e1,u)]*wt[e1[~np.isin(e1,u)]]));gross.append(g)
   eta=np.array(eta);gross=np.array(gross);ref=math.fsum(w['signed'][q]);total=math.fsum(eta);assert abs(total-ref)<1e-15,(n,name,total,ref)
   if n==8:sel[name]=choose(eta,32).tolist()
   ids=sel[name];actual=mixed(a,b,n,ids);delta=actual-b[f'S{n}'];assert np.max(actual-np.diag(actual.diagonal()))<=0 and np.max(abs(actual.sum(0)))<1e-12*np.max(abs(actual))
   arr[f'{name}_{n}_L']=actual;arr[f'{name}_{n}_x']=x
   E=np.zeros(N);sset=set(ids)
   for i in range(len(pairs)):E+=(b if i in sset else a)[f'parentE{n}'][i]
   assert np.linalg.norm(x@actual-E)/np.linalg.norm(E)<2e-9
   mixed_events[name].update({f'x{n}':x,f'S{n}':actual,f'E{n}':E})
   for k in ['pairs','nu0','dnu','z0','temperature','neutral']:mixed_events[name][k]=a[k]
   for k in ['mass','m2']:mixed_events[name][k]=np.where(np.isin(np.arange(len(pairs)),ids),b[k],a[k])
   rank_abs=np.argsort(-abs(eta),kind='stable')[:32];proxy=np.abs(b['m2']-a['m2']);rank_m=np.argsort(-proxy,kind='stable')[:32]
   row=dict(n=n,state=name,reference=ref,parent_sum=total,closure=total-ref,gross=float(gross.sum()),signed_sum=float(total),selected=ids,pairs=pairs[ids].tolist(),selected_prediction=math.fsum(eta[ids]),remaining_prediction=math.fsum(eta[i] for i in range(len(eta)) if i not in ids),top_abs_prediction=math.fsum(eta[rank_abs]),m2_proxy_prediction=math.fsum(eta[rank_m]),spearman_m2_proxy=rankcorr(proxy,abs(eta)),spearman_coarse_m2=rankcorr(a['m2'],abs(eta)),spearman_mass_delta=rankcorr(abs(b['mass']-a['mass']),abs(eta)),graph_error_relative=float(np.linalg.norm(delta)/np.linalg.norm(b[f'S{n}'])),parent_reconstruction='bitwise_equal',source=[sha(D/l/name/'EVENT.npz') for l in ['angular','joint']])
   rows.append(row);native[f'{name}_{n}_eta']=eta;native[f'{name}_{n}_gross']=gross;native[f'{name}_{n}_pairs']=pairs
 (D/'signed').mkdir(exist_ok=False)
 for name,z in mixed_events.items():
  (D/'signed'/name).mkdir();np.savez_compressed(D/'signed'/name/'EVENT.npz',**z)
 np.savez_compressed(D/'signed/LIFTED.npz',**arr);np.savez_compressed(D/'PARENT_DUAL.npz',**native)
 put(D/'PARENT_DUAL.json',dict(rows=rows,selection=sel,selected_per_state=32,raw_sha=sha(D/'PARENT_DUAL.npz'),mixed_sha=sha(D/'signed/LIFTED.npz'),scope='exact parent attribution of prior finite dual; greedy n8 selection, n16 heldout mesh; full reference needed; mass/jump moment proxies diagnostic only'))
 print([(r['n'],r['state'],r['reference'],r['remaining_prediction'],r['spearman_m2_proxy']) for r in rows],flush=True)
if __name__=='__main__':main()
