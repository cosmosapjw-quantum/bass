"""Source-equivalent Type-I owner tangent and spin-constrained positive screen atoms."""
from pathlib import Path
import json,hashlib,subprocess as sp,tempfile,sys,time
import numpy as np
from scipy.linalg import expm_frechet
from scipy.optimize import linprog
from scipy.sparse import eye,hstack,csr_matrix
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore';PRIOR=D.parent/'r118c4n_rei_stage_owner';V=D.parent/'r118c4s_material_tangent'
sys.path.insert(0,str(V))
from study import cell
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(x):return float(np.linalg.norm(x))
def rel(x,y):return norm(x-y)/max(norm(y),1e-300)
def stf(A):return A-np.eye(3)*np.trace(A)/3
r=1/np.sqrt(2);t=1/np.sqrt(6)
E=np.array([[[r,0,0],[0,-r,0],[0,0,0]],[[-t,0,0],[0,-t,0],[0,0,2*t]],[[0,r,0],[r,0,0],[0,0,0]],[[0,0,r],[0,0,0],[r,0,0]],[[0,0,0],[0,0,r],[0,r,0]]])
mat=lambda s:np.einsum('i,ijk->jk',s,E);vec=lambda A:np.einsum('ijk,jk->i',E,A)
def grid(nt,np0):
 x,w=leggauss(nt);ph=np.arange(np0)*2*np.pi/np0;m,p=np.meshgrid(x,ph,indexing='ij');return np.stack([np.sqrt(1-m*m)*np.cos(p),np.sqrt(1-m*m)*np.sin(p),m],axis=-1).reshape(-1,3),np.repeat(w*2*np.pi/np0,np0)
def dyad(n):
 th=np.arccos(np.clip(n[:,2],-1,1));ph=np.arctan2(n[:,1],n[:,0]);return np.c_[np.cos(th)*np.cos(ph),np.cos(th)*np.sin(ph),-np.sin(th)],np.c_[-np.sin(ph),np.cos(ph),np.zeros(len(n))]
def synth(Y,c,n):
 z=np.einsum('nsj,sj->ns',Y,c);I=z[:,0].real;Q=(z[:,1].real+z[:,2].real)/2;U=(z[:,1].imag-z[:,2].imag)/2
 t,p=dyad(n);P=np.eye(3)-n[:,:,None]*n[:,None,:];T=t[:,:,None]*t[:,None,:]-p[:,:,None]*p[:,None,:];U0=t[:,:,None]*p[:,None,:]+p[:,:,None]*t[:,None,:]
 return .5*(I[:,None,None]*P+Q[:,None,None]*T+U[:,None,None]*U0)
def analyze(Y,X,n,w):
 t,p=dyad(n);I=np.trace(X,axis1=1,axis2=2);Q=np.einsum('ni,nij,nj->n',t,X,t)-np.einsum('ni,nij,nj->n',p,X,p);U=2*np.einsum('ni,nij,nj->n',t,X,p);return np.einsum('n,nsj,ns->sj',w,Y.conj(),np.c_[I,Q+1j*U,Q-1j*U])
def pack(s):
 l,v,F,c=s;return np.r_[l,v,F.ravel(),np.stack([c.real,c.imag],axis=-1).ravel()]
def unpack(y):return y[0],y[1:6],y[6:15].reshape(3,3),y[15:].reshape(3,25,2)@np.array([1,1j])
def pmat(row):return np.array([[row[2],row[5],row[6]],[row[5],row[3],row[7]],[row[6],row[7],row[4]]])
def particles(n,w):
 x,wx=leggauss(32);y=30*(1+x);nm=np.sum(30*wx*y**3/(1+np.exp(y)));qq=[];ww=[];mm=[];cold=.315+3.7562511328953514e-5;ON=3.7562511328953514e-5
 for mass,j in [(.001,E[1]),(.05,.6*E[2]+.8*E[3])]:
  m=mass/.00016763891604963858;cold-=ON/2*np.sum(30*wx*y*y*np.hypot(y,m)/(1+np.exp(y)))/nm;de=np.exp(-.03*np.einsum('ni,ij,nj->n',n,j,n));qq.append((n[:,None,:]*y[None,:,None]).reshape(-1,3));ww.append((ON/2*30*wx[None,:]*y[None,:]**2/(1+np.exp(de[:,None]*y[None,:]))/nm*w[:,None]/(4*np.pi)).ravel());mm.append(np.full(len(n)*len(y),m))
 return np.concatenate(qq),np.concatenate(ww),np.concatenate(mm),cold
def polar(Ys,grids,beamY,u):
 def features(n,Y):
  t,p=dyad(n);pol=np.stack([t,p,(t+p)/np.sqrt(2),(t-p)/np.sqrt(2)],axis=1);N=np.repeat(n,4,axis=0);v=pol.reshape(-1,3);X=v[:,:,None]*v[:,None,:];J=X[:,[0,1,0,0,1],[0,1,1,2,2]];P=N[:,[0,1,0,0,1],[0,1,1,2,2]]*N[:,[0,1,1,2,2],[0,1,1,2,2]] if False else np.c_[N[:,0]**2,N[:,1]**2,N[:,0]*N[:,1],N[:,0]*N[:,2],N[:,1]*N[:,2]]
  Y=np.repeat(Y,4,axis=0);tt=np.repeat(t,4,axis=0);pp=np.repeat(p,4,axis=0);q=np.sum(v*tt,axis=1)**2-np.sum(v*pp,axis=1)**2;uu=2*np.sum(v*tt,axis=1)*np.sum(v*pp,axis=1);coeff=Y[:,:,:16].conj()*np.c_[np.ones(len(v)),q+1j*uu,q-1j*uu][:,:,None];f=np.c_[np.ones(len(v)),N,P,J,coeff.real.reshape(len(v),-1),coeff.imag.reshape(len(v),-1)];return f,pol
 f0,_=features(grids[0][0],Ys[0]);prior0=np.repeat(grids[0][1]/(4*np.pi)/4,4);base=prior0@f0;bf,_=features(u[None,:],beamY);rows=[];arrays={}
 for k,((n,w),Y) in enumerate(zip(grids,Ys)):
  f,pol=features(n,Y);prior=np.repeat(w/w.sum()/4,4);K=len(f);ineq=hstack([-eye(K,format='csr'),csr_matrix(prior[:,None])],format='csr');eq=np.c_[f.T,np.zeros(f.shape[1])]
  for delta in [.1,.01,.001]:
   for polfrac in [0.,.9,1.]:
    target=delta*base+(1-delta)*((1+polfrac)/2*bf[0]+(1-polfrac)/2*bf[1]);fit=linprog(np.r_[np.zeros(K),-1.],A_ub=ineq,b_ub=np.zeros(K),A_eq=eq,b_eq=target,bounds=[(0,None)]*K+[(0,1)],method='highs',options={'primal_feasibility_tolerance':1e-9});row=dict(grid=k,rays=len(n),delta=delta,polarization=polfrac,feasible=bool(fit.success),status=int(fit.status))
    if fit.success:
     q=fit.x[:-1];X=np.einsum('na,nai,naj->nij',q.reshape(-1,4),pol,pol)/(w/w.sum())[:,None,None];Z,_,_=cell(n,w,X,.7,0.);r0=norm(q@f-target);energy=lambda Z:np.sum(w*np.trace(Z,axis1=1,axis2=2))
     row.update(residual=r0,margin=float(fit.x[-1]),min_eig=float(np.linalg.eigvalsh(X).min()),collision_min_eig=float(np.linalg.eigvalsh(Z).min()),energy_gap=float(abs(energy(Z)/energy(X)-1)),after_harmonic_norm=norm(analyze(Y,Z,n,w)))
     assert r0<1e-8 and row['min_eig']>-1e-8 and row['collision_min_eig']>-1e-8 and row['energy_gap']<1e-10
     arrays[f'{k}_{delta:g}_{polfrac:g}']=X;arrays[f'{k}_{delta:g}_{polfrac:g}_out']=Z
    rows.append(row)
  arrays[f'n_{k}']=n;arrays[f'w_{k}']=w
 return rows,arrays
def main():
 a0=1/21;OL=.684908;OG=5.4437488671046486e-5;C=299792458.*6.6524587051e-29/2.1842852410855023e-18
 prev=np.load(V/'STAGES.npz')['0_0_input'];n,w=prev[:,:3],prev[:,3];u=np.array([.23,.4,.887]);u/=norm(u);v=n[np.argmax(n@u)];c=v@u;k=np.cross(v,u);K=np.array([[0,-k[2],k[1]],[k[2],0,-k[0]],[-k[1],k[0],0]]);R=np.eye(3)+K+K@K/(1+c);nd,wd=grid(16,32);grids=[(n,w),(np.r_[n,n@R.T],np.r_[w/2,w/2]),(nd,wd)]
 alln=np.concatenate([g[0] for g in grids]+[u[None,:]])
 with tempfile.TemporaryDirectory(prefix='c4t_bass_') as tmp:
  f=Path(tmp)/'directions.csv';np.savetxt(f,alln,delimiter=',',fmt='%.17e');build=sp.run(['cargo','build','--release','--lib','--locked','--offline'],cwd=B,capture_output=True,text=True,timeout=180);(D/'BUILD.log').write_text(build.stdout+build.stderr);build.check_returncode()
  exe=Path(tmp)/'native';lib=B/'target/release/deps/libbianchi_rustcore.rlib';cmd=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'native.rs'),'-o',str(exe)];sp.run(cmd,check=True,timeout=120);args=[str(PRIOR/(x+'_stage.csv')) for x in ['base','H+0.01','H-0.01']];raw=sp.check_output([str(exe),'basis',str(f)],text=True,timeout=120);hist=sp.check_output([str(exe),*args],text=True,timeout=120);meta=dict(native_sha=sha(D/'native.rs'),binary_sha=sha(exe),owner_sha=sha(B/'src/kinetic/owned_thomson.rs'),matter_sha=sha(B/'src/kinetic/owned_vlasov.rs'),tables={Path(p).name:sha(Path(p)) for p in args})
 G=np.zeros((5,3,25,25),complex);Y=np.zeros((len(alln),3,25),complex);gn=[]
 for l in raw.splitlines():
  z=l.split(',')
  if z[0]=='G':G[tuple(map(int,z[1:5]))]=complex(float(z[5]),float(z[6]))
  elif z[0]=='Y':Y[tuple(map(int,z[1:4]))]=complex(float(z[4]),float(z[5]))
  else:gn.append([float(x) for x in z[2:]])
 gn=np.array(gn);assert norm(gn[:,:3]-n)<1e-12 and norm(gn[:,3]-w)<1e-12;Y0=Y[:len(n)];Ys=np.split(Y[:-1],np.cumsum([len(x[0]) for x in grids])[:-1]);states={};mats={}
 for l in hist.splitlines():
  z=l.split(',');key=(int(z[1]),float(z[2]),int(z[3]));a=np.array(list(map(float,z[4:])))
  if z[0]=='state':states[key]=np.r_[a[1],a[3:]];mats[key]=[a[0],a[2]]
  else:mats[key].extend(a.tolist())
 base=np.loadtxt(args[0],delimiter=',');der=(np.loadtxt(args[1],delimiter=',')-np.loadtxt(args[2],delimiter=','))/.02;q,wt,mass,cold=particles(n,w)
 def radiation(c,dc,s,ds,dt,tau,dtau):
  A=np.einsum('b,bsij->sij',s,G);dA=np.einsum('b,bsij->sij',ds,G);h=dt/2;assert h*10*norm(s)<.5
  def stream(x,dx):
   def f(v,dv):return np.einsum('sij,sj->si',A,v),np.einsum('sij,sj->si',A,dv)+np.einsum('sij,sj->si',dA,v)
   k1,d1=f(x,dx);k2,d2=f(x+h*k1/2,dx+h*d1/2);k3,d3=f(x+h*k2/2,dx+h*d2/2);k4,d4=f(x+h*k3,dx+h*d3);fac=np.exp(-4*h);return fac*(x+h*(k1+2*k2+2*k3+k4)/6),fac*(dx+h*(d1+2*d2+2*d3+d4)/6)
  x,dx=stream(c,dc);X=synth(Y0,x,n);dX=synth(Y0,dx,n);_,dY,delta=cell(n,w,X,tau,dtau);_,_,ddelta=cell(n,w,dX,tau,0.);return stream(x+analyze(Y0,delta,n,w),dx+analyze(Y0,dY+ddelta,n,w))
 def matter(a,s,ds,idx,case):
  l,v,F,c=s;dl,dv,dF,dc=ds;inv=np.linalg.inv(F).T;z=q@inv.T;dz=-z@dF@inv.T # row-vector: dz= -v^T dF F^-1
  en=np.hypot(np.linalg.norm(z,axis=1),a*mass);de=np.sum(z*dz,axis=1)/en
  rho=(cold*a+wt@en)/a**4;drho=wt@de/a**4;P0=np.einsum('n,ni,nj->ij',wt/en,z,z)/a**4;dP=(np.einsum('n,ni,nj->ij',wt/en,dz,z)+np.einsum('n,ni,nj->ij',wt/en,z,dz)-np.einsum('n,ni,nj->ij',wt*de/en**2,z,z))/a**4
  I=np.einsum('nj,j->n',Y0[:,0],c[0]).real;dI=np.einsum('nj,j->n',Y0[:,0],dc[0]).real;sc=OG/a0**4/(4*np.pi);rho+=sc*(w@I);drho+=sc*(w@dI);P0+=sc*np.einsum('n,ni,nj->ij',w*I,n,n);dP+=sc*np.einsum('n,ni,nj->ij',w*dI,n,n)
  amp=1 if case==0 else 1e16;neamp=1 if case==0 else 1e7
  return rho+base[idx,1],P0+pmat(base[idx]),drho+amp*der[idx,1],dP+amp*pmat(der[idx]),neamp*base[idx,8],neamp*der[idx,8]
 def update(old,dold,at,dat,M,dt):
  l,s,F,c=old;dl,ds,dF,dc=dold;la,sa,Fa,ca=at;dla,dsa,dFa,dca=dat;rho,P,drho,dP,ne,dne=M;h2=np.exp(2*la);q=sa@sa/3+(rho+np.trace(P))/(2*h2)-OL/h2;dq=2*sa@dsa/3+(drho+np.trace(dP)-2*(rho+np.trace(P))*dla)/(2*h2)+2*OL/h2*dla;sn=s+dt*((q-2)*sa+3*vec(P)/h2);dsn=ds+dt*((q-2)*dsa+dq*sa+3*vec(dP-2*P*dla)/h2);fn,dfn=expm_frechet(mat(sa)*dt,mat(dsa)*dt);tau=C*ne*np.exp(-la)*dt;dta=C*np.exp(-la)*dt*(dne-ne*dla);cn,dcn=radiation(c,dc,sa,dsa,dt,tau,dta)
  return (l-dt*(1+q),sn,fn@F,cn),(dl-dt*dq,dsn,dfn@F+fn@dF,dcn)
 rows=[];arr={'G':G,'Y':Y,'directions':alln,'n':n,'w':w}
 for case in [0,1]:
  state=unpack(states[case,0.,0]);d=unpack(np.zeros(165));assert len(pack(state))==165
  for k in range(4):
   a=base[2*k,0];dt=base[2*k,10];M=matter(a,state,d,2*k,case);half,dh=update(state,d,state,d,M,dt/2);Mh=matter(base[2*k+1,0],half,dh,2*k+1,case);new,dnew=update(state,d,half,dh,Mh,dt);state,d=new,dnew;y=pack(state);dy=pack(d);ref=states[case,0.,k+1];rho,P,_,_,_,_=matter(base[2*k+2,0],state,d,2*k+2,case);nm=np.array(mats[case,0.,k+1][2:]);mr=np.r_[rho-base[2*k+2,1],(P-pmat(base[2*k+2])).ravel()]
   tests=[]
   if case==1:
    for ep in [.003,.001,.0003]:
     fd=(states[case,ep,k+1]-states[case,-ep,k+1])/(2*ep);tests.append(dict(eps=ep,relative=rel(fd,dy),blocks=[rel(fd[i:j],dy[i:j]) for i,j in [(0,1),(1,6),(6,15),(15,165)]],absolute=norm(fd-dy)));arr[f'fd_{case}_{k+1}_{ep:g}']=fd
   row=dict(case=case,step=k+1,primal=rel(y,ref),matter_relative=rel(mr,nm),tangent_norm=norm(dy),tangent_blocks=[norm(dy[i:j]) for i,j in [(0,1),(1,6),(6,15),(15,165)]],det_tangent=float(np.trace(np.linalg.solve(state[2],d[2]))),tests=tests);assert row['primal']<1e-11 and row['matter_relative']<1e-11
   rows.append(row);arr[f'base_{case}_{k+1}']=y;arr[f'tangent_{case}_{k+1}']=dy;arr[f'native_{case}_{k+1}']=ref;print(json.dumps(row),flush=True)
 pol,pa=polar(Ys,grids,Y[-1:],u);np.savez_compressed(D/'OWNER.npz',**arr);np.savez_compressed(D/'POLAR.npz',**pa);(D/'RESULT.json').write_text(json.dumps(dict(rows=rows,polar=pol,meta=meta,scope='analytic discrete prescribed-table Type I owner, source-equivalent Python using native Lie and spin matrices; actual native trajectory controls; polarized LP adds spin l<=3, source-equivalent arbitrary-grid collision, not live chemistry'),indent=2,allow_nan=False)+'\n');print(json.dumps(dict(feasible=[sum(x['feasible'] for x in pol if x['grid']==k) for k in range(3)])),flush=True)
if __name__=='__main__':main()
