"""Co-rotating positive polarized beam merge on native harmonic basis and Thomson cell.
Controlled beams on an actual quadrature grid, not a general angular inverse.
"""
from pathlib import Path
import sys,json,hashlib,subprocess as sp,tempfile
import numpy as np
D=Path(__file__).resolve().parent;T=D.parent/'r118c4t_owner_spin';U=D.parent/'r118c4u_live_direction';B=D.parents[1]/'_rustcore';sys.path.insert(0,str(U))
from spin import dyad,cell,analyze
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(x):return float(np.linalg.norm(x))
def rot(a,b):
 v=np.cross(a,b);K=np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
 R=np.eye(3)+K+K@K/(1+a@b)
 assert norm(R@a-b)<1e-12 and norm(R.T@R-np.eye(3))<1e-12
 return R
def main():
 z=np.load(T/'OWNER.npz');n0=z['n'];w0=z['w'];assert abs(w0.sum()-4*np.pi)<1e-12
 n0=n0/np.linalg.norm(n0,axis=1)[:,None];u=n0[7];e=dyad(u[None,:])[0][0];w=np.tile(w0/3,3);rows=[];arr={};src=U/'basis.rs'
 with tempfile.TemporaryDirectory(prefix='c4ac_pol_') as t:
  tmp=Path(t);exe=tmp/'basis';lib=B/'target/release/deps/libbianchi_rustcore.rlib'
  sp.run(['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(src),'-o',str(exe)],check=True,timeout=120)
  bs=sha(exe)
  for delta in [.1,.001,1e-5,1e-7]:
   v=u*np.cos(delta)+e*np.sin(delta);v/=norm(v)
   weights=np.array([.37,.61]);m=weights[0]*u+weights[1]*v;m/=norm(m)
   n=np.concatenate([n0,n0@rot(u,v).T,n0@rot(u,m).T]);j=[7,len(n0)+7,2*len(n0)+7]
   assert norm(n[j]-[u,v,m])<1e-12
   p=tmp/'n.csv';np.savetxt(p,n,delimiter=',',fmt='%.17e');raw=sp.check_output([str(exe),'basis',str(p)],text=True,timeout=120)
   Y=np.zeros((len(n),3,25),complex)
   for line in raw.splitlines():
    a=line.split(',')
    if a[0]=='Y':Y[tuple(map(int,a[1:4]))]=complex(float(a[4]),float(a[5]))
   assert np.count_nonzero(Y)>0
   t0,p0=dyad(m[None,:]);t0=t0[0];p0=p0[0];P=np.eye(3)-n[:,:,None]*n[:,None,:]
   for kind in ['aligned','opposed','mixed']:
    X0=.02*P/2;X=X0.copy();M=X0.copy();direct=[];merged=[];bounds=0.
    for i,a in enumerate([u,v]):
     angle=0. if i==0 or kind=='aligned' else np.pi/2 if kind=='opposed' else .43
     b0=np.cos(angle)*t0+np.sin(angle)*p0;b1=np.cross(m,b0);degree=.93 if kind!='mixed' or i==0 else .4
     C=weights[i]*((1+degree)/2*np.outer(b0,b0)+(1-degree)/2*np.outer(b1,b1))
     R=rot(m,a);E=R@C@R.T;X[j[i]]+=E/(w[j[i]]/(4*np.pi));M[j[2]]+=C/(w[j[2]]/(4*np.pi));direct.append(E);merged.append(C)
     bounds+=2*norm(E)*np.linalg.norm(R-np.eye(3),2)
    J=np.einsum('n,nij->ij',w/(4*np.pi),X);JM=np.einsum('n,nij->ij',w/(4*np.pi),M);err=norm(JM-J)
    assert err<=bounds+1e-15
    def chk(A):
     en=float(np.sum(w*np.trace(A,axis1=1,axis2=2))/(4*np.pi));ps=float(np.linalg.eigvalsh(A).min());trans=norm(np.einsum('nij,nj->ni',A,n))/max(norm(A),1e-300)
     assert abs(en-1)<1e-11 and ps>-1e-11 and trans<1e-12
     return en,ps,trans
    a=chk(X);b=chk(M);Z,_,_=cell(n,w,X,.7,0.);W,_,_=cell(n,w,M,.7,0.);c=chk(Z);d=chk(W)
    coef=analyze(Y,X,n,w);cc=analyze(Y,M,n,w);cz=analyze(Y,Z,n,w);cw=analyze(Y,W,n,w)
    row=dict(separation=delta,polarization=kind,rays=len(n),coherency_abs=err,coherency_bound=bounds,spin_relative=norm(cc-coef)/norm(coef),thomson_spin_relative=norm(cw-cz)/norm(cz),trace_defect=max(abs(x[0]-1) for x in [a,b,c,d]),min_psd=min(x[1] for x in [a,b,c,d]),max_transverse=max(x[2] for x in [a,b,c,d]))
    rows.append(row);key=f'{delta:g}_{kind}';arr[key+'_pre']=coef;arr[key+'_merged']=cc;arr[key+'_post']=cz;arr[key+'_postmerged']=cw;print(json.dumps(row),flush=True)
 out=dict(rows=rows,basis_sha=sha(src),basis_binary_sha=bs,owner_sha=sha(T/'OWNER.npz'),cell_sha=sha(D.parent/'r118c4s_material_tangent/study.py'),scope='controlled polarized near-beam pair, exact co-rotation, native spin<=4 basis, source-equivalent rest Thomson cell; no general angular merging criterion or KHW polarized kernel')
 (D/'POLAR.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(D/'POLAR.npz',**arr)
if __name__=='__main__':main()
