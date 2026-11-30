"""Fixed-cardinality robust signed parent selection over two meshes and two primal states."""
from pathlib import Path
import numpy as np, math,json,hashlib,time,sys
from scipy.constants import c
from scipy.stats import spearmanr
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4am_signed_pairs'
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def upper(p,n,i):
 ptr=p[f'ptr{n}'];s=slice(ptr[i],ptr[i+1]);return p[f'edges{n}'][s],p[f'values{n}'][s]
def mixed(p,q,n,ids):
 N=len(p[f'x{n}']);a=np.zeros(N*N);ids=set(ids)
 for i in range(len(p['pairs'])):
  e,v=upper(q if i in ids else p,n,i);a[e]+=v
 a=a.reshape(N,N);a=-(a+a.T);np.fill_diagonal(a,-a.sum(1));return a
def objective(r):
 return float(np.max(abs(r))),float(np.linalg.norm(r))
def solve(v,k,initial=None):
 """Greedy plus strictly improving swaps, preserve cardinality. No optimality theorem."""
 assert v.ndim==2 and np.isfinite(v).all() and 0<k<=v.shape[1]
 m,N=v.shape;tot=np.sum(v,axis=1);sel=[];r=tot.copy()
 if initial is None:
  for i in range(k):
   d=r[:,None]-v;z=np.max(abs(d),axis=0);z[sel]=np.inf
   j=int(np.argmin(z));sel.append(j);r-=v[:,j]
 else:sel=list(map(int,initial));assert len(set(sel))==k
 r=tot-np.sum(v[:,sel],axis=1);start=objective(r);steps=0
 for _ in range(512):
  other=np.setdiff1d(np.arange(N),sel);d=r[:,None,None]+v[:,sel,None]-v[:,None,other]
  z=np.max(abs(d),axis=0);i,j=np.unravel_index(np.argmin(z),z.shape)
  if z[i,j]>=np.max(abs(r))-1e-15*max(1.,np.max(abs(r))):break
  sel[i]=int(other[j]);r=tot-np.sum(v[:,sel],axis=1);steps+=1
 return np.array(sorted(sel),int),dict(initial=start[0],final=objective(r)[0],swaps=steps,residual=r.tolist())
def contraction(a,b,n,W,ii,jj):
 N=len(a[f'x{n}']);den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
 w=np.zeros(N*N);w[ii*N+jj]=W/den;v=[];coarse=[]
 for i in range(len(a['pairs'])):
  e0,v0=upper(a,n,i);e1,v1=upper(b,n,i);c0=math.fsum(v0*w[e0]);c1=math.fsum(v1*w[e1]);v.append(c1-c0);coarse.append(c0)
 return np.array(v),np.array(coarse)
def proxy_features(a,n,coarse):
 p=a['pairs'];x=a[f'x{n}'][::n];i,j=p.T;m=a['mass'];m2=a['m2']
 def lognorm(v):return np.log10(np.maximum(abs(v)/max(float(np.max(abs(v))),1e-300),1e-70))
 return np.column_stack([np.ones(len(p)),lognorm(m),lognorm(m2),lognorm(coarse),np.sign(coarse),abs((x[i]+x[j])/2)/21.25,abs(x[j]-x[i])/42.5])
def proxy_crossvalidate(features,eta):
 rows=[]
 for n in [8,16]:
  names=sorted(k[0] for k in features if k[1]==n)
  for name in names:
   train=[x for x in names if x!=name];X=np.vstack([features[k,n] for k in train]);y=np.concatenate([np.log10(np.maximum(abs(eta[k,n])/max(np.max(abs(eta[k,n])),1e-300),1e-70)) for k in train])
   # ridge regression uses only coarse features and fine labels from other states
   a=np.linalg.solve(X.T@X+np.eye(X.shape[1])*.1,X.T@y);pred=features[name,n]@a
   truth=abs(eta[name,n]);rank=np.argsort(-pred,kind='stable')[:32];actual=np.argsort(-truth,kind='stable')[:32]
   corr=float(spearmanr(pred,truth).statistic)
   rows.append(dict(n=n,holdout_state=name,train=train,spearman=corr,top32_overlap=len(set(rank)&set(actual)),gross_capture=float(truth[rank].sum()/truth.sum()),oracle_gross_capture=float(truth[actual].sum()/truth.sum()),signed_residual_fraction=float(abs(math.fsum(eta[name,n])-math.fsum(eta[name,n][rank]))/max(abs(math.fsum(eta[name,n])),1e-300))))
 return rows
def main():
 st=time.monotonic();prior=load(Y/'PARENT_DUAL.json');old=np.load(Y/'PARENT_DUAL.npz');states=load(D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json')['states'][1:]
 names=[s['name'] for s in states];w={n:dict(np.load(D/f'WEIGHT_{n}.npz')) for n in [8,16]};raw={};rows=[];etas={};features={};arr={};outdir=D/'robust';outdir.mkdir(exist_ok=False)
 for s in states:
  name=s['name'];a,b=[dict(np.load(Y/l/name/'EVENT.npz')) for l in ['angular','joint']];pairs=a['pairs'];N=len(pairs);assert N==459 and np.array_equal(pairs,b['pairs'])
  vec=[];den=[];new={}
  for n in [8,16]:
   z=w[n];i=int(np.flatnonzero(z['state_names']==name)[0]);v,c0=contraction(a,b,n,z['W'][i],z['edge_i'],z['edge_j']);prev=old[f'{name}_{n}_eta'];ids=prior['selection'][name]
   assert abs(math.fsum(v[i] for i in range(N) if i not in ids)-math.fsum(z['signed'][i]))<1e-15
   new[n]=v;etas[name,n]=v;features[name,n]=proxy_features(a,n,c0)
   for v0 in [prev,v]:
    norm=max(abs(math.fsum(v0)),1e-3*math.fsum(abs(v0)),1e-300);vec.append(v0/norm);den.append(norm)
   raw[f'{name}_{n}_eta_updated']=v;raw[f'{name}_{n}_eta_prior']=prev;raw[f'{name}_{n}_coarse_contraction']=c0
  V=np.array(vec);ids0=prior['selection'][name]
  s1,r1=solve(V,32);s2,r2=solve(V,32,ids0);ids,diag=(s1,r1) if r1['final']<r2['final'] else (s2,r2)
  assert len(set(ids))==32;sd=set(ids);results={}
  for n in [8,16]:
   S=mixed(a,b,n,ids);x=a[f'x{n}'];E=np.zeros(len(x))
   for i in range(N):E+=(b if i in sd else a)[f'parentE{n}'][i]
   assert np.max(S-np.diag(S.diagonal()))<=0 and np.max(abs(S.sum(0)))<1e-12*np.max(abs(S))
   assert np.linalg.norm(x@S-E)/np.linalg.norm(E)<2e-9
   results.update({f'x{n}':x,f'S{n}':S,f'E{n}':E});arr.update({f'{name}_{n}_L':S,f'{name}_{n}_x':x})
   for k in ['pairs','nu0','dnu','z0','temperature','neutral']:results[k]=a[k]
   for k in ['mass','m2']:results[k]=np.where(np.isin(np.arange(N),ids),b[k],a[k])
  (outdir/name).mkdir();np.savez_compressed(outdir/name/'EVENT.npz',**results)
  rows.append(dict(state=name,selected=ids.tolist(),previous=ids0,overlap=len(set(ids)&set(ids0)),normalizers=den,previous_residual=(V.sum(1)-V[:,ids0].sum(1)).tolist(),greedy=r1,prior_seed=r2,chosen=diag,predicted_updated_remaining={str(n):math.fsum(new[n][i] for i in range(N) if i not in sd) for n in [8,16]}))
 np.savez_compressed(outdir/'LIFTED.npz',**arr);np.savez_compressed(D/'ROBUST.npz',**raw)
 out=dict(rows=rows,proxy=proxy_crossvalidate(features,etas),scope='fixed budget 32 parents per state optimized on both n8 and n16, old and mixed-primal reference-dual weights; no heldout mesh; proxy leave-one-state-out coarse features and fine labels from other states only, not embedded online estimator',raw_sha=sha(D/'ROBUST.npz'),mixed_sha=sha(outdir/'LIFTED.npz'),seconds=time.monotonic()-st)
 put(D/'ROBUST.json',out);print(json.dumps(out,indent=2),flush=True)
if __name__=='__main__':main()
