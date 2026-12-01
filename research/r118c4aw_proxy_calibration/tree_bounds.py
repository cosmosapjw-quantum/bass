"""Positive-sum tree Poincare lower and cut Rayleigh upper; no floating interval certificate."""
import numpy as np,math,json,hashlib
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree,connected_components
from scipy.linalg import eigh
from scipy.constants import h,k,c
from numpy.polynomial.legendre import leggauss
from pathlib import Path
D=Path(__file__).resolve().parent
def bounds(C,pi):
    n=len(pi);assert n>1 and np.array_equal(C,C.T) and np.all(C>=0) and np.all(pi>0)
    m=C>0;assert connected_components(csr_matrix(m),directed=False)[0]==1
    # Maximum-conductance spanning tree: monotone transform of positive edge weights.
    cost=np.zeros_like(C);cost[m]=1+np.log(C[m].max())-np.log(C[m])
    t=minimum_spanning_tree(csr_matrix(cost)).tocoo();assert len(t.data)==n-1
    adj=[[] for _ in range(n)]
    for i,j in zip(t.row,t.col):adj[i].append(j);adj[j].append(i)
    parent=np.full(n,-1,int);parent[0]=0;order=[0]
    for i in order:
        for j in adj[i]:
            if parent[j]<0:parent[j]=i;order.append(j)
    assert len(order)==n
    B=np.zeros((n,n-1),bool);eidx=np.array(order[1:],int);ec=C[eidx,parent[eidx]]
    for i in range(n):
        j=i
        while j!=0:
            # map each tree edge to its rooted subtree
            j0=j;j=parent[j0];B[i,np.flatnonzero(eidx==j0)[0]]=True
    p=np.asarray(pi,np.longdouble);P=p.sum();terms=[];upper=[]
    for j in range(n-1):
        A=B[:,j];a=p[A].sum();b=p[~A].sum();mass=a*b/P
        terms.append(mass/np.longdouble(ec[j]))
        cross=np.asarray(C[np.ix_(A,~A)],np.longdouble).sum()
        upper.append(cross/mass)
    tr=np.sum(np.asarray(terms,np.longdouble));lo=1/tr;hi=min(upper)
    # Covariance of rooted-subtree indicators. PSD K, lambda_max<=trace(K).
    # A second valid exact-arithmetic norm bound is max row sum of |K|.
    # Normalize by trace to avoid inverse weak-edge scales. Form centered columns
    # using positive complementary masses instead of cancellation in 1-p.
    left=p@B;right=p@(~B);q=np.asarray(np.sqrt(p)[:,None]*np.where(B,right[None,:]/P,-left[None,:]/P)/np.sqrt(np.asarray(ec,np.longdouble)*tr)[None,:],float)
    K=q.T@q;norm=float(np.max(np.sum(abs(K),axis=1)));assert abs(np.trace(K)-1)<1e-10 and norm>0
    lo2=lo/np.longdouble(norm)
    # numerical norm-based bound, not outward-rounded; trace and cut use positive sums.
    lower=max(lo,lo2)*(1-64*np.finfo(float).eps);hi=hi*(1+64*np.finfo(float).eps);assert lower<=hi*(1+1e-10)
    return dict(lower_s_inv=float(lower),upper_s_inv=float(hi),trace_lower_s_inv=float(lo),cut_upper_s_inv=float(hi),tree_row_norm=norm,bracket_ratio=float(hi/lower),cut_tree_edge=[int(eidx[int(np.argmin(upper))]),int(parent[eidx[int(np.argmin(upper))]])],tree_min_conductance=float(ec.min()),weakest_edge=float(C[m].min()),strongest_edge=float(C[m].max()))
def main():
    rows=[]
    for st in ['state0','state886','state1773','state1329']:
        f=D/'rebase'/st/'EVENT.npz';z=np.load(f);T=float(z['temperature']);nu0=float(z['nu0']);d=float(z['dnu']);nh=float(z['neutral']);den=float(z['z0'])*8*np.pi*nu0**2*d/c**3*nh
        for n in [8,16]:
            x=z[f'x{n}'];faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];gl,gw=leggauss(12);l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
            pi=np.sum(w*(1+d*v/nu0)**2*np.exp(-h*d*v/(k*T)),axis=1)
            C=-z[f'S{n}']/den*nh;np.fill_diagonal(C,0)
            row=dict(state=st,n=n,source_sha=hashlib.sha256(f.read_bytes()).hexdigest(),**bounds(C,pi));rows.append(row);print(row,flush=True)
    (D/'SPECTRAL_BOUNDS.json').write_text(json.dumps(dict(scope='Exact-arithmetic tree trace/norm Poincare inequality and cut test upper; evaluated numerically on finite collision-only graph, not directed-rounding certified or full evolution',rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
