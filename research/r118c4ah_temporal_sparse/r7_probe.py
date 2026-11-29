"""Bounded theory probe; all claims are finite float64 checks."""
from pathlib import Path
import numpy as np,json,hashlib,math
from scipy.linalg import helmert,eigh,null_space
from scipy.sparse.csgraph import connected_components
D=Path(__file__).resolve().parent;src=D.parent/'r118c4ag_nonlocal_closure/EVENT_GRAPH.npz'
z=np.load(src);rows=[]
for tag in ['state0_8','native_snapshot_0','native_snapshot_8']:
 L=z[tag+'_L'];x=z[tag+'_x'];N=len(x);scale=np.max(L.diagonal());A=L/scale;c=-A.copy();np.fill_diagonal(c,0)
 nc,labels=connected_components(c>0,directed=False);assert nc==1,(tag,nc)
 degree=A.diagonal();inv=1/np.sqrt(degree);normalized=A*inv[:,None]*inv[None,:];U=null_space(np.sqrt(degree)[None,:]);w,V=eigh(U.T@normalized@U);assert w.min()>0
 B=inv[:,None]*(U@V)/np.sqrt(w)[None,:];adj=np.sum(np.diff(B,axis=0)**2,axis=1);d=np.diff(x)
 i,j=np.where(np.triu(c,2)>0);long=c[i,j];ell=x[j]-x[i]
 cost=np.array([c[a,b]*((x[b]-x[a])*math.fsum(adj[a:b]/d[a:b])-np.sum((B[a]-B[b])**2)) for a,b in zip(i,j)])
 assert cost.min()>-1e-10
 order=np.lexsort((j,i,cost))
 for eps in [.001,.01,.1]:
  total=0.;chosen=[]
  for a in order:
   q=max(0,float(cost[a]));new=np.nextafter(total+q,np.inf)
   if new>eps:break
   total=new;chosen.append(a)
  C=c.copy();add=np.zeros(N-1)
  for a in chosen:
   ii,jj=i[a],j[a];f=C[ii,jj]*(x[jj]-x[ii]);C[ii,jj]=C[jj,ii]=0;add[ii:jj]+=f/d[ii:jj]
  C[np.arange(N-1),np.arange(1,N)]+=add;C[np.arange(1,N),np.arange(N-1)]+=add
  T=np.diag(C.sum(1))-C;Delta=T-A;H=B.T@Delta@B;g=eigh((H+H.T)/2,eigvals_only=True)
  er=np.linalg.norm(Delta@x)/np.linalg.norm(A@x);rn=np.linalg.norm(Delta@np.ones(N))/np.linalg.norm(A)
  row=dict(tag=tag,nodes=N,epsilon=eps,components=int(nc),lambda_min=float(w[0]),condition=float(w[-1]/w[0]),edges_before=int(np.count_nonzero(np.triu(c,1))),edges_after=int(np.count_nonzero(np.triu(C,1))),removed_long=len(chosen),trace_budget_up=float(total),actual_trace=float(np.trace(H)),generalized_min=float(g[0]),generalized_max=float(g[-1]),energy_row_relative=float(er),constant_relative=float(rn),min_conductance=float(C.min()),min_raw_cost=float(cost.min()))
  assert er<1e-10 and g[0]>-1e-9 and g[-1]<eps+1e-9,row
  rows.append(row);print(json.dumps(row),flush=True)
out=dict(input_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),assertion_tested='3 actual matrices x 3 budgets: positive path compression, energy row, numerical generalized bound',rows=rows)
(D/'R7_PROBE.json').write_text(json.dumps(out,indent=2)+'\n')
