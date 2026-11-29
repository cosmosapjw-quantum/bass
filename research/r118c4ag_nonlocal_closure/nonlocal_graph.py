"""Positive nonlocal edge-flux reallocation, exact energy row, mode fit and holdout.
All target matrices are the actual C4AE weak event quadratures. No native-rate fit.
"""
from pathlib import Path
import json,hashlib,time
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack,eye
from scipy.optimize import linprog
D=Path(__file__).resolve().parent;W=D.parent/'r118c4ae_weak_recoil';Y=D.parent/'r118c4af_positive_source';R=Path.home()/'Downloads/htt_r109_original_rec/research/r118c4ae_physical_moments'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def form(L,a):return float(.5*np.sum(-L*(a[:,None]-a[None,:])**2))
def solve_graph(x,S,L0,modes,width):
 N=len(x);dx=np.diff(x);F=-np.diag(L0,1)*dx;assert F.min()>0
 ed=[(i,j) for i in range(N) for j in range(i+2,min(N,i+width+1))]
 if not ed:return L0.copy(),dict(status='ADJACENT',edges=0,objective=None,repair=1.)
 i,j=np.array(ed).T;E=len(i);cap=np.array([min(F[a:b]) for a,b in ed]);row=np.concatenate([np.arange(a,b) for a,b in ed]);col=np.repeat(np.arange(E),j-i)
 B=coo_matrix((cap[col]/F[row],(row,col)),shape=(N-1,E)).tocsr()
 # Each long edge replaces exactly equal crossing flux on every short edge.
 # Action change is long-edge chord minus the adjacent path response.
 DD=[];rhs=[]
 for a in modes:
  t=S@a;sc=max(abs(t));v=(a[j]-a[i])/(x[j]-x[i]);dv=np.diff(a)/dx
  rr=np.r_[i,j,row,row+1];cc=np.r_[np.arange(E),np.arange(E),col,col];vv=np.r_[-cap*v,cap*v,cap[col]*dv[row],-cap[col]*dv[row]]/sc
  DD.append(coo_matrix((vv,(rr,cc)),shape=(N,E)).tocsr());rhs.append((t-L0@a)/sc)
 M=vstack(DD).tocsr();y=np.concatenate(rhs);one=csr_matrix(-np.ones((len(y),1)))
 A=vstack([hstack([B,csr_matrix((N-1,1))]),hstack([M,one]),hstack([-M,one])]).tocsr()
 r=linprog(np.r_[np.zeros(E),1.],A_ub=A,b_ub=np.r_[np.ones(N-1),y,-y],bounds=[(0,1)]*E+[(0,None)],method='highs',options={'time_limit':45,'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
 if not r.success:return L0.copy(),dict(status='LP_REFUSED',message=r.message,edges=E,objective=None,repair=1.)
 # One roundoff repair scales the feasible long flows, then reconstructs the
 # adjacent residual in extended precision. Preserve all cut budgets, no clipping.
 q=np.asarray(r.x[:E],np.longdouble);assert q.min()>=0
 used=np.zeros(N-1,dtype=np.longdouble)
 for a,b,t in zip(i,j,q*cap):used[a:b]+=t
 fac=np.longdouble(1-2e-12)/max(np.longdouble(1),max(used/F));used*=fac
 left=F.astype(np.longdouble)-used;assert left.min()>0
 L=np.zeros_like(S);L[i,j]=-np.asarray(q*cap*fac/(x[j]-x[i]),float);L[j,i]=L[i,j];ii=np.arange(N-1);L[ii,ii+1]=-np.asarray(left/dx,float);L[ii+1,ii]=L[ii,ii+1];np.fill_diagonal(L,-L.sum(0))
 assert np.max(L-np.diag(L.diagonal()))<=0 and rel(L@x,L0@x)<1e-10
 return L,dict(status='OPTIMAL',edges=E,used_long=int(np.sum(q>0)),objective=float(r.fun),repair=float(fac),max_cut_residual=float(max(abs((left+used)/F-1))))
def main():
 p=np.load(Y/'POSITIVE.npz');m=np.load(R/'MOMENTS.npz');src=np.load(Y/'SOURCE.npz');s=np.load(Y/'EVOLUTION_weak.npz');rows=[];out={}
 for name,index in [('state0',0),('state886',886),('state1773',1773),('native_snapshot',None)]:
  z=np.load(W/name/'WEAK.npz')
  for n in ([0,1,2,4,8] if index is None else [1,2,4,8]):
   tag=f'{name}_{n}';x=z[f'x{n}'];S=z[f'S{n}'];L0=p[tag+'_L'];b=z[f'E{n}'];assert rel(L0@x,b)<1e-10
   ar=np.interp(x,m['x'],m['act']);ar=(ar-ar.mean())/max(abs(ar-ar.mean()))
   actual=ar if index is None or n==0 else s[f'{n}_responsive_1_dy'][index]/p[tag+'_pi'];actual=actual-actual.mean();actual/=max(max(abs(actual)),1e-300)
   modes={'linear':x,'quadratic':x*x,'localized':np.exp(-x*x/4),'archived':ar,'cubic':x**3,'smooth':np.sin(x/4),'actual':actual,'oscillatory':np.cos(x*1.3)}
   train=['quadratic','localized','archived'];widths=[1,4,min(len(x)-1,16)] if n else [1,4,len(x)-1]
   best=None
   for width in widths:
    start=time.monotonic();L,info=solve_graph(x,S,L0,[modes[k] for k in train],width)
    eig=np.linalg.eigvalsh(L0-L);upper=float(eig[0]/max(np.linalg.norm(L0,2),1e-300));assert upper>-1e-10
    met=[]
    for k,v in modes.items():
     a=v-v.mean();fs=form(S,a);f0=form(L0,a);f1=form(L,a);met.append(dict(mode=k,train=k in train,weak_form=fs,chain_form=f0,graph_form=f1,action_relative=rel(L@a,S@a),chain_action_relative=rel(L0@a,S@a),form_ratio=f1/max(fs,1e-300)))
    rr=dict(source=name,n=n,width=width,nodes=len(x),row_relative=rel(L@x,b),jump2_relative=abs(x@L@x-z['m2'].sum())/z['m2'].sum(),chain_upper_eig_scaled=upper,seconds=time.monotonic()-start,solver=info,modes=met)
    assert rr['row_relative']<1e-10 and rr['jump2_relative']<1e-10
    rows.append(rr);out[tag+f'_w{width}']=L
    score=max(q['action_relative'] for q in met if q['train'])
    if info['status'] in ['OPTIMAL','ADJACENT'] and (best is None or score<best[0]):best=(score,width,L)
    print(tag,width,info['status'],'train',score,'held',[(q['mode'],q['action_relative']) for q in met if not q['train']],flush=True)
   out[tag+'_selected']=best[2];out[tag+'_selected_width']=best[1];out[tag+'_x']=x
 np.savez_compressed(D/'NONLOCAL.npz',**out);(D/'NONLOCAL.json').write_text(json.dumps(dict(rows=rows,inputs={k:sha(W/k/'WEAK.npz') for k in ['state0','state886','state1773','native_snapshot']},positive_sha=sha(Y/'POSITIVE.npz'),archive_sha=sha(R/'MOMENTS.npz'),source_sha=sha(Y/'EVOLUTION_weak.npz'),scope='actual weak energy row exactly preserved; constrained positive long-edge approximation; trained modes and held-out modes separate'),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
