"""Positive path compression; real-arithmetic theorem in R5, finite checks here."""
from pathlib import Path
import numpy as np,json,hashlib,math,argparse,time
from scipy.linalg import eigh,null_space
from scipy.sparse.csgraph import connected_components
D=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def compress(L,x,eps):
 L=np.asarray(L,dtype=float);x=np.asarray(x,dtype=float);N=len(x)
 if N<2 or L.shape!=(N,N) or not np.isfinite(L).all() or not np.isfinite(x).all() or np.any(np.diff(x)<=0) or not np.isfinite(eps) or eps<0:raise ValueError('invalid graph domain')
 if np.min(L.diagonal())<=0:raise ValueError('nonpositive graph degree')
 if np.max(abs(L.sum(1))/L.diagonal())>1e-12:raise ValueError('graph rows do not annihilate constants')
 scale=float(np.max(L.diagonal()));A=L/scale;c=-A.copy();np.fill_diagonal(c,0)
 if np.min(c)<0 or np.linalg.norm(A-A.T)>1e-12*np.linalg.norm(A):raise ValueError('not symmetric positive-conductance graph')
 nc,labels=connected_components(c>0,directed=False)
 # Current implementation domain is connected graphs; isolated/interleaved
 # components are refused instead of using an invalid pseudoinverse budget.
 if nc!=1:raise ValueError('kernel condition: disconnected graph refused')
 degree=A.diagonal();inv=1/np.sqrt(degree);normalized=A*inv[:,None]*inv[None,:]
 U=null_space(np.sqrt(degree)[None,:]);w,V=eigh(U.T@normalized@U)
 if w[0]<=0:raise ValueError('normalized graph nonpositive on range')
 B=inv[:,None]*(U@V)/np.sqrt(w)[None,:]
 adj=np.sum(np.diff(B,axis=0)**2,axis=1);d=np.diff(x)
 i,j=np.where(np.triu(c,2)>0)
 costs=np.array([c[a,b]*((x[b]-x[a])*math.fsum(adj[a:b]/d[a:b])-np.sum((B[a]-B[b])**2)) for a,b in zip(i,j)])
 if costs.size and np.min(costs)<-1e-12:raise ValueError('negative PSD trace cost')
 order=np.lexsort((j,i,costs));total=0.;chosen=[]
 for a in order:
  new=float(np.nextafter(total+max(0,float(costs[a])),np.inf))
  if new>eps:break
  total=new;chosen.append(int(a))
 C=c.copy();add=np.zeros(N-1)
 for a in chosen:
  ii,jj=i[a],j[a];f=C[ii,jj]*(x[jj]-x[ii]);C[ii,jj]=C[jj,ii]=0
  add[ii:jj]+=f/d[ii:jj]
 C[np.arange(N-1),np.arange(1,N)]+=add;C[np.arange(1,N),np.arange(N-1)]+=add
 T=np.diag(C.sum(1))-C;Delta=T-A;H=B.T@Delta@B;g=eigh((H+H.T)/2,eigvals_only=True)
 er=float(np.linalg.norm(Delta@x)/max(np.linalg.norm(A@x),1e-300))
 rr=float(np.linalg.norm(Delta@np.ones(N))/np.linalg.norm(A))
 row=dict(nodes=N,epsilon=eps,components=int(nc),normalized_lambda_min=float(w[0]),normalized_condition=float(w[-1]/w[0]),degree_ratio=float(max(degree)/min(degree)),edges_before=int(np.count_nonzero(np.triu(c,1))),edges_after=int(np.count_nonzero(np.triu(C,1))),removed_long=len(chosen),added_path_links=int(np.sum((np.diag(c,1)==0)&(add>0))),trace_budget_up=total,actual_trace=float(np.trace(H)),generalized_min=float(g[0]),generalized_max=float(g[-1]),energy_row_relative=er,constant_relative=rr,min_conductance=float(C.min()),min_raw_cost=float(costs.min()) if len(costs) else None)
 assert er<1e-10 and g[0]>-1e-9 and g[-1]<eps+1e-9 and C.min()>=0,row
 return T*scale,row,B/np.sqrt(scale)
def main():
 t0=time.monotonic();src=D.parent/'r118c4ag_nonlocal_closure/EVENT_GRAPH.npz';z=np.load(src);out={};rows=[]
 for tag in sorted(k[:-2] for k in z.files if k.endswith('_L')):
  name,n=tag.rsplit('_',1);W=np.load(D.parent/'r118c4ae_weak_recoil'/name/'WEAK.npz');S=W['S'+n]
  for eps in [.001,.01,.1]:
   T,r,B=compress(z[tag+'_L'],z[tag+'_x'],eps);r['tag']=tag
   H=B.T@(T-S)@B;r['weak_lower_generalized_min']=float(eigh((H+H.T)/2,eigvals_only=True)[0]);assert r['weak_lower_generalized_min']>-1e-7,r
   rows.append(r);out[tag+f'_e{eps:g}']=T;out[tag+'_x']=z[tag+'_x'];print(json.dumps(r),flush=True)
 # One genuine negative-domain regression, independently supplied by parent CAS.
 bad=np.array([[1,0,-1],[0,0,0],[-1,0,1.]])
 try:compress(bad,np.array([0.,1.,2.]),.01)
 except ValueError as ex:refusal=str(ex)
 else:raise AssertionError('disconnected-kernel regression did not refuse')
 # Two-node exact identity and no edge replacement.
 two=np.array([[2.,-2.],[-2.,2.]]);T,r,_=compress(two,np.array([0.,3.]),.1);assert np.array_equal(T,two) and r['removed_long']==0
 np.savez_compressed(D/'SPARSE.npz',**out)
 result=dict(rows=rows,input_sha256=sha(src),script_sha256=sha(Path(__file__)),output_sha256=sha(D/'SPARSE.npz'),disconnected_refusal=refusal,two_node_exact=True,seconds=time.monotonic()-t0,scope='17 matrices x 3 finite float64 budgets; connected-graph implementation; real arithmetic theorem separate')
 (D/'SPARSE.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
