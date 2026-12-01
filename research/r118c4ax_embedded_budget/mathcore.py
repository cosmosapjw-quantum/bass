import numpy as np,math
from scipy.linalg import eigh,qr
from scipy.sparse.csgraph import connected_components
from scipy.sparse import csr_matrix
def envelope(w,a,ia,b,ib):
    ix=np.union1d(ia,ib);v=np.zeros(len(ix))
    np.add.at(v,np.searchsorted(ix,ia),-a);np.add.at(v,np.searchsorted(ix,ib),b)
    terms=w[ix]*v
    return math.fsum(terms),math.fsum(abs(terms))
def laplacian_gap(C,pi):
    assert np.all(pi>0) and np.array_equal(C,C.T) and np.all(C>=0) and np.all(np.diag(C)==0)
    num,labels=connected_components(csr_matrix(C>0),directed=False)
    vals=[];null=[];scales=[]
    for k in range(num):
        idx=np.flatnonzero(labels==k);p=pi[idx];G=C[np.ix_(idx,idx)]
        if len(idx)==1:continue
        H=(np.diag(G.sum(1))-G)/np.sqrt(p[:,None]*p[None,:]);scale=float(np.max(np.diag(H)));assert scale>0
        u=np.sqrt(p);u/=np.linalg.norm(u);Q=qr(u[:,None],mode='full')[0][:,1:]
        T=Q.T@(H/scale)@Q;T=(T+T.T)/2
        e,v=eigh(T,subset_by_index=[0,0]);vec=Q@v[:,0];f=vec/np.sqrt(p)
        ii,jj=np.triu_indices(len(idx),1);rq=math.fsum(G[ii,jj]*(f[ii]-f[jj])**2)
        assert rq>=0
        estimate=float(e[0]*scale);res=float(np.linalg.norm(H@vec-estimate*vec)/scale)
        nd=float(np.linalg.norm(H@u)/scale)
        vals.append(dict(size=len(idx),eigen_s_inv=estimate,rayleigh_s_inv=float(rq),residual_scaled=res,null_scaled=nd,scale=scale,relative_gap=float(rq/scale),dirichlet_relative=float(abs(estimate-rq)/max(rq,1e-300))))
        null.append(nd);scales.append(scale)
    if not vals:return dict(components=int(num),sizes=np.bincount(labels).tolist(),gap_s_inv=0.,dirichlet_relative=0.,resolved=False,component_rows=[])
    row=min(vals,key=lambda x:x['rayleigh_s_inv'])
    resolved=row['relative_gap']>1e-12 and row['dirichlet_relative']<1e-3 and row['residual_scaled']<1e-12
    return dict(components=int(num),sizes=np.bincount(labels).tolist(),gap_s_inv=row['rayleigh_s_inv'] if num==1 else 0.,min_nonzero_rayleigh_s_inv=row['rayleigh_s_inv'],dirichlet_relative=row['dirichlet_relative'],resolved=bool(resolved),component_rows=vals)
