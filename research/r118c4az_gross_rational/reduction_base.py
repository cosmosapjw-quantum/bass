"""Observable-only SPD resolvent reduction with residual-square goal enclosure."""
from pathlib import Path
import numpy as np,math,json,hashlib,time
from scipy.linalg import solve
from scipy.constants import h,k,c
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;X=D.parent/'r118c4ax_embedded_budget'
def basis(H,f,m):
    f=np.asarray(f,float);v=f/np.linalg.norm(f);vs=[]
    for i in range(min(m,len(f))):
        vs.append(v.copy())
        V=np.column_stack(vs);r=H@v
        for _ in range(2):r-=V@(V.T@r)
        n=np.linalg.norm(r)
        if n<1e-14*max(np.linalg.norm(H@v),1e-300):break
        v=r/n
    return np.column_stack(vs)
def reduce_goal(H,f,t,m,V=None,ref=None):
    f=np.asarray(f,float);H=np.asarray(H,float);assert t>=0 and np.allclose(H,H.T,rtol=1e-13,atol=1e-300)
    norm=np.linalg.norm(f);assert norm>0;f=f/norm
    A=np.eye(len(f))+t*H
    if V is None:V=basis(H,f,m)
    else:V=V[:,:min(m,V.shape[1])]
    r0=solve(A,f,assume_a='pos',check_finite=False) if ref is None else ref
    # Evaluate on symmetric positive shifted operator, no small-eigenvalue extraction.
    T=V.T@A@V;T=(T+T.T)/2;u=V@solve(T,V.T@f,assume_a='pos',check_finite=False);r=f-A@u
    q=float(f@u);q0=float(f@r0);err=q0-q;b=float(r@r)
    orth=float(np.linalg.norm(V.T@V-np.eye(V.shape[1]),ord=np.inf));rr=float(np.linalg.norm(f-A@r0))
    defect=float(abs(err-(r0-u)@A@(r0-u)))
    assert rr<1e-7 and orth<1e-10 and np.linalg.norm(V.T@r)<1e-7
    assert err>=-1e-9 and err<=b+1e-9 and defect<1e-8,(q0,q,b,defect,rr)
    return dict(dimension=V.shape[1],goal=q,reference=q0,error=err,bound=b,full_residual=rr,orthogonality=orth,galerkin_residual=float(np.linalg.norm(V.T@r)),energy_identity_defect=defect)
def graph(p,n):
    z=np.load(p);T=float(z['temperature']);nu0=float(z['nu0']);d=float(z['dnu']);nh=float(z['neutral']);den=float(z['z0'])*8*np.pi*nu0**2*d/c**3*nh
    x=z[f'x{n}'];faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];gl,gw=leggauss(12);l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
    pi=np.sum(w*(1+d*v/nu0)**2*np.exp(-h*d*v/(k*T)),axis=1)
    C=-z[f'S{n}']/den*nh;np.fill_diagonal(C,0)
    assert np.all(C>=0) and np.array_equal(C,C.T) and np.all(pi>0)
    H=(np.diag(C.sum(1))-C)/np.sqrt(pi[:,None]*pi[None,:]);H=(H+H.T)/2
    return x,pi,C,H
def main():
    start=time.monotonic();rows=[];raw={}
    for scope in [X,D]:
      p=scope/'rebase/state0/EVENT.npz'
      for n in [8,16]:
        x,pi,C,H=graph(p,n);N=len(x)
        for label,g in [('x',x),('x2',x*x)]:
          f=np.sqrt(pi)*(g-pi@g/pi.sum());f/=np.linalg.norm(f)
          m1=float(f@H@f);E=.5*np.sum(C*(g[:,None]-g[None,:])**2)/(pi@((g-pi@g/pi.sum())**2));assert abs(m1-E)<1e-11*E
          V=basis(H,f,64);tag=f'{scope.name}_{n}_{label}';raw[tag+'_V']=V;raw[tag+'_f']=f
          for fac in [.01,.1,1.,10.]:
            t=fac/m1;A=np.eye(N)+t*H;r=solve(A,f,assume_a='pos',check_finite=False);vals=[]
            for dim in [4,8,16,32,64]:
              vals.append(reduce_goal(H,f,t,dim,V=V,ref=r))
            assert all(vals[i+1]['goal']>=vals[i]['goal']-1e-9 for i in range(len(vals)-1))
            rows.append(dict(graph=scope.name,source_sha=hashlib.sha256(p.read_bytes()).hexdigest(),n=n,observable=label,mean_rate_s_inv=m1,t_s=t,time_scaled=fac,reference_dimension=N,rows=vals))
          print('REDUCTION',scope.name,n,label,[(v['time_scaled'],v['rows'][-1]['error'],v['rows'][-1]['bound']) for v in rows[-4:]],flush=True)
    np.savez_compressed(D/'REDUCTION.npz',**raw)
    (D/'REDUCTION.json').write_text(json.dumps(dict(scope='Frozen collision-only normalized observable resolvent. Galerkin variational error and residual-square bound in exact arithmetic; numerical evaluation not interval arithmetic; no positive reduced stock or coupled time integration claim.',rows=rows,raw_sha=hashlib.sha256((D/'REDUCTION.npz').read_bytes()).hexdigest(),seconds=time.monotonic()-start),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
