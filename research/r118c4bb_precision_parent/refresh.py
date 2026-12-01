"""Finite row-constrained dual for actual two matched BASS histories."""
from pathlib import Path
import numpy as np, math,json,hashlib,sys,time
from scipy.constants import h,k,c,e
from scipy.interpolate import PchipInterpolator
from scipy.linalg import lu_factor,lu_solve
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4au_refreshed_dual'; PREV=D.parent/'r118c4at_wing_budget';R=Path.home()/'Downloads/htt_r109_original_rec/research'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def hats(x,q):
 j=np.minimum(len(x)-2,np.searchsorted(x,q,side='right')-1);assert j.min()>=0 and q.max()<=x[-1]
 f=(q-x[j])/(x[j+1]-x[j]);P=np.zeros((len(x),len(q)));P[j,np.arange(len(q))]=1-f;P[j+1,np.arange(len(q))]=f
 return P
def carry(z,ix):
 z=z.copy();v=z[ix];z[ix]=0;return z+v
def dual_step(M,g,znext,ixnext):
 rhs=g+(carry(znext,ixnext) if ixnext is not None else 0)
 return lu_solve(lu_factor(M,check_finite=False),rhs,trans=1,check_finite=False),rhs
def selftest():
 M=np.array([[2.,-.4],[1.,1.3]]);g=np.array([.2,.5]);z=np.array([.3,-.2])
 w,r=dual_step(M,g,z,1);B=np.array([[1.,0.],[1.,1.]])
 assert np.max(abs(M.T@w-g-B.T@z))<1e-14
def main(n):
 global Y,PREV
 OUT=D
 if len(sys.argv)>2 and sys.argv[2]=='final':
  Y=D;PREV=D.parent/'r118c4az_gross_rational';OUT=D/'final_dual';OUT.mkdir(exist_ok=True)
 selftest();start=time.monotonic()
 hist=R/'r118c4y_physical_owner/physical_updated.npz';geo=R/'r118c4y_physical_owner/PHYSICAL2.npz';a=np.load(hist);g=np.load(geo);u=a['u'];srcpath=D.parent/'r118c4af_positive_source/SOURCE.npz';s=np.load(srcpath)
 bind=load(D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json');states=sorted(bind['states'][1:],key=lambda r:r['T']);Ts=np.array([r['T'] for r in states]);P0=Y/'rebase';zs=[[np.load(P0/r['name']/'EVENT.npz') for r in states]]
 x=zs[0][0][f'x{n}'];N=len(x);assert N==35*n+1
 nu0=float(zs[0][0]['nu0']);coef=float(zs[0][0]['dnu'])/np.sqrt(Ts[0]);X=PchipInterpolator(u,a['y'][:,0]);Tm=PchipInterpolator(u,3000*a['y'][:,1]);dTm=Tm.derivative();H=PchipInterpolator(u,np.log(g['base_h']*2.1842852410855023e-18));v0=next(v for v in states if v['index']==0)
 nH0=v0['nHI']/(1-v0['x'])*np.exp(3*u[0]);Tr0=v0['Tr']*np.exp(u[0]);scale=8*np.pi*nu0**2*coef*np.sqrt(Tm(u[0]))/c**3/(nH0*np.exp(-3*u[0]))*1e-17
 gl,gw=leggauss(12);faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
 K=[]
 for st,z in zip(states,zs[0]):
  assert np.array_equal(x,z[f'x{n}']);den=float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral']);C=-z[f'S{n}']/den;np.fill_diagonal(C,0);assert C.min()>=0;K.append(C)
 p=Y/'runs'/f'rebase_{n}';meta=load(p/'RESULT.json');raw=np.load(p/'TRAJECTORY.npz');assert meta['source_sha']==sha(srcpath) and meta['geometry_sha']==sha(geo) and meta['history_sha']==sha(hist) and meta['scale_photons_H']==scale
 clock=raw[f'{n}_responsive_2_u'];ya=raw[f'{n}_responsive_2_dy'];la=raw[f'{n}_responsive_2_ledger'];assert np.array_equal(clock[::2],u)
 prev=D/'baseline'/'runs'/f'rebase_{n}';oldmeta=load(prev/'RESULT.json');oldraw=np.load(prev/'TRAJECTORY.npz');yb=oldraw[f'{n}_responsive_2_dy']
 assert np.array_equal(clock,oldraw[f'{n}_responsive_2_u']) and ya.shape==yb.shape
 assert all(oldmeta[key]==meta[key] for key in ['source_sha','geometry_sha','history_sha','scale_photons_H'])
 ii,jj=np.triu_indices(N,1);dx=x[ii]-x[jj];W=np.zeros((len(states),len(ii)));Wmix=np.zeros_like(W);Wh=np.zeros(len(ii));adj=np.zeros_like(ya);znext=np.zeros(N);ixnext=None;res=[];pr=[]
 dK=[]
 for st,Cn in zip(states,K):
  old=np.load(PREV/'rebase'/st['name']/'EVENT.npz');new=np.load(P0/st['name']/'EVENT.npz')
  assert all(np.array_equal(old[key],new[key]) for key in ['nu0','dnu','z0','temperature','neutral',f'x{n}'])
  den=float(old['z0'])*8*np.pi*float(old['nu0'])**2*float(old['dnu'])/c**3*float(old['neutral'])
  delta=Cn+old[f'S{n}']/den;np.fill_diagonal(delta,0);dK.append(delta[ii,jj])
 for step in range(len(clock)-2,-1,-1):
  i=step//2;t,t1=clock[step:step+2];dt=t1-t;mid=(t+t1)/2
  T=float(Tm(mid));d=coef*np.sqrt(T);nh=nH0*np.exp(-3*mid);trr=Tr0*np.exp(-mid);phase=8*np.pi*nu0**2*d/c**3/nh/scale;Hf=np.exp(H(mid));j=min(len(Ts)-2,max(0,int(np.searchsorted(Ts,T)-1)));f=(T-Ts[j])/(Ts[j+1]-Ts[j]);fac=nh*(1-X(mid))/Hf
  C=((1-f)*K[j]+f*K[j+1])*fac
  m=w*(1+d*v/nu0)**2;zr=np.exp(-h*d*v/(k*T));gg=m.sum(1);pi=(m*zr).sum(1);f0=np.exp(-h*(nu0+d*v)/(k*trr));zz=np.expm1(h*d*v/k*(1/T-1/trr));a0=phase*np.exp(-h*nu0/(k*trr));ar=a0*((m*zr*(zz+f0)/(1-f0)).sum(1)/pi)
  speed=nu0/d+faces*(1+.5*float(dTm(mid))/T);rate=speed[:-1]*(1+d*faces[:-1]/nu0)**2/gg;bluefac=speed[-1]*(1+d*faces[-1]/nu0)**2*phase
  P=hats(x,(s['nu']-nu0)/d);em=P@s['emit'][i]/scale;kap=s['sink'][i];bl=bluefac*s['outer'][i,3];kn=P@kap/(gg*phase*scale);ix=int(np.argmax(pi));sumrow=1+dt*kn;sumrow[0]+=dt*rate[0]
  L=C/pi[None,:];np.fill_diagonal(L,-L.sum(0));L[np.arange(N-1),np.arange(1,N)]+=rate[1:];L[np.arange(N),np.arange(N)]-=rate+kn;M=np.eye(N)-dt*L;M[ix]=sumrow
  ep=h*d/e;gx=(C*(x[:,None]-x[None,:])).sum(0);grad=dt*ep*gx/pi
  z,rhs=dual_step(M,grad,znext,ixnext);adj[step+1]=z
  ac=ar+ya[step+1]/pi;zd=z.copy();zd[ix]=0.;weights=dt*(ac[jj]-ac[ii])*(zd[ii]-zd[jj]+ep*dx)*scale
  acold=ar+yb[step+1]/pi;wm=dt*(acold[jj]-acold[ii])*(zd[ii]-zd[jj]+ep*dx)*scale
  for st,wt in [(j,1-f),(j+1,f)]:
   W[st]+=wt*fac*weights;Wmix[st]+=wt*fac*wm
  if 1297<=i<1361:Wh+=fac*weights
  err=rhs-M.T@z
  res.append(float(np.max(abs(err))/max(np.max(abs(rhs)),np.max(abs(M).T@abs(z)),1e-300)))
  F=C*(ac[None,:]-ac[:,None]);q=dt*ep*.5*np.sum((x[:,None]-x[None,:])*F);pr.append(float((q-la[step,0])*scale))
  znext=z;ixnext=ix
  if step%800==0:print(n,step,'elapsed',time.monotonic()-start,flush=True)
 assert max(res)<1e-12
 np.savez_compressed(OUT/f"WEIGHT_{n}.npz",clock=clock,edge_i=ii,edge_j=jj,W=W,W_mixed=Wmix,W_hold=Wh,x=x,pairs=zs[0][0]['pairs'],state_names=np.array([v["name"] for v in states]),adj=adj,dual_relative=np.array(res))
 gap=meta['rows'][0]['collision_eV_H']-oldmeta['rows'][0]['collision_eV_H'];extended_gap=float((np.sum(la[:,0],dtype=np.longdouble)-np.sum(oldraw[f'{n}_responsive_2_ledger'][:,0],dtype=np.longdouble))*np.longdouble(scale))
 mixed=math.fsum(float(v) for row,dk in zip(Wmix,dK) for v in row*dk)
 tangent=math.fsum(float(v) for row,dk in zip(W,dK) for v in row*dk)
 gross=math.fsum(float(v) for row,dk in zip(Wmix,dK) for v in abs(row*dk))
 gate=bool(abs(gap-mixed)<=max(1e-17,1e-4*abs(gap)))
 result=dict(n=n,full_replay_gate_pass=gate,finite_gap=gap,extended_gap=extended_gap,exact_mixed_prediction=mixed,mixed_defect=gap-mixed,absolute_mixed_contributions=gross,current_tangent_prediction=tangent,tangent_defect=gap-tangent,steps=len(res),max_relative_dual_residual=max(res),ledger_replay_defect=math.fsum(pr),seconds=time.monotonic()-start,raw_sha=sha(OUT/f"WEIGHT_{n}.npz"),coarse_trajectory_sha=sha(p/'TRAJECTORY.npz'),coarse_inputs={v["name"]:sha(P0/v['name']/'EVENT.npz') for v in states},holdout_owner_window=[1297,1361],scope=f'current {Y.name} reference discrete adjoint and exact mixed finite comparison to {PREV.name}; fixed owner only',previous_trajectory_sha=sha(prev/'TRAJECTORY.npz'))
 put(OUT/f"WEIGHT_{n}.json",result);print(result,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
