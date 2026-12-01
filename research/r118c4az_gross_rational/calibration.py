"""Finite proxy calibration and localization of Rayleigh trial modes."""
import numpy as np,math,json,hashlib
from pathlib import Path
from scipy.constants import h,k,c
from numpy.polynomial.legendre import leggauss
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
D=Path(__file__).resolve().parent
def compare(proxy,actual,embedded):
    return dict(signed_ratio=actual/proxy if proxy else None,sign_agrees=bool(np.sign(proxy)==np.sign(actual)),abs_ratio=abs(actual/proxy) if proxy else None,embedded_over_actual=abs(embedded/actual) if actual else None)
def cut_metrics(C,pi,mask,x):
    p=np.asarray(pi,np.longdouble);P=p.sum();a=p[mask].sum();b=p[~mask].sum();assert a>0 and b>0
    var=a*b/P;cut=np.asarray(C[np.ix_(mask,~mask)],np.longdouble).sum()
    f=np.where(mask,b/P,-a/P)
    def overlap(g):
        g=np.asarray(g,np.longdouble);g=g-(p@g)/P;v=p@(g*g)
        return float((p@(f*g))**2/(var*v)) if v>0 else 0.
    return dict(rate_s_inv=float(cut/var),mass_fraction=float(a/P),size=int(mask.sum()),overlap_x=overlap(x),overlap_x2=overlap(x*x),cut_conductance=float(cut),x_min=float(x[mask].min()),x_max=float(x[mask].max()),indices=np.flatnonzero(mask).tolist())
def tree_cuts(C):
    m=C>0;cost=np.zeros_like(C);cost[m]=1+np.log(C[m].max())-np.log(C[m]);t=minimum_spanning_tree(csr_matrix(cost)).tocoo()
    n=len(C);assert len(t.data)==n-1
    adj=[[] for _ in range(n)]
    for i,j in zip(t.row,t.col):adj[i].append(j);adj[j].append(i)
    par=np.full(n,-1,int);par[0]=0;order=[0]
    for i in order:
        for j in adj[i]:
            if par[j]<0:par[j]=i;order.append(j)
    B=np.eye(n,dtype=bool)
    for i in order[:0:-1]:B[par[i]]|=B[i]
    return B[1:]
def main():
 rows=[]
 for st in ['state0','state886','state1773','state1329']:
  f=D/'rebase'/st/'EVENT.npz';z=np.load(f);T=float(z['temperature']);nu0=float(z['nu0']);d=float(z['dnu']);nh=float(z['neutral']);den=float(z['z0'])*8*np.pi*nu0**2*d/c**3*nh
  for n in [8,16]:
   x=z[f'x{n}'];N=len(x);faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];gl,gw=leggauss(12);l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
   pi=np.sum(w*(1+d*v/nu0)**2*np.exp(-h*d*v/(k*T)),axis=1)
   C=-z[f'S{n}']/den*nh;np.fill_diagonal(C,0);assert np.array_equal(C,C.T) and (C>=0).all()
   groups={'singleton':np.eye(N,dtype=bool),'prefix':np.arange(N)[None,:]<np.arange(1,N)[:,None],'tree':tree_cuts(C)}
   best={};stats={}
   for fam,masks in groups.items():
    r=[cut_metrics(C,pi,q,x) for q in masks];assert all(q['rate_s_inv']>0 and 0<=q['overlap_x']<=1+1e-12 and 0<=q['overlap_x2']<=1+1e-12 for q in r)
    r.sort(key=lambda a:a['rate_s_inv']);best[fam]=r[:5];stats[fam]=dict(count=len(r),min=r[0]['rate_s_inv'],median=float(np.median([q['rate_s_inv'] for q in r])))
   row=dict(state=st,n=n,input_sha=hashlib.sha256(f.read_bytes()).hexdigest(),best=best,stats=stats,min_exit=float(np.min(C.sum(1)/pi)),max_exit=float(np.max(C.sum(1)/pi)))
   rows.append(row);print(st,n,[(k,v[0]['rate_s_inv'],v[0]['size'],v[0]['overlap_x']) for k,v in best.items()],flush=True)
 (D/'CUTS.json').write_text(json.dumps(dict(scope='Frozen collision-only trial Rayleigh upper bounds and overlap, not eigenmode identification',rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
