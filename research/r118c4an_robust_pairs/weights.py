"""Finite row-constrained dual for actual two matched BASS histories."""
from pathlib import Path
import numpy as np, math,json,hashlib,sys,time
from scipy.constants import h,k,c,e
from scipy.interpolate import PchipInterpolator
from scipy.linalg import lu_factor,lu_solve
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ak_angular_goal';R=Path.home()/'Downloads/htt_r109_original_rec/research'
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
 selftest();start=time.monotonic()
 hist=R/'r118c4y_physical_owner/physical_updated.npz';geo=R/'r118c4y_physical_owner/PHYSICAL2.npz';a=np.load(hist);g=np.load(geo);u=a['u'];srcpath=D.parent/'r118c4af_positive_source/SOURCE.npz';s=np.load(srcpath)
 bind=load(D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json');states=sorted(bind['states'][1:],key=lambda r:r['T']);Ts=np.array([r['T'] for r in states]);P0=D.parent/'r118c4am_signed_pairs';zs=[[np.load(root/lane/r['name']/'EVENT.npz') for r in states] for root,lane in [(P0,'signed'),(Y,'joint')]]
 x=zs[0][0][f'x{n}'];N=len(x);assert N==35*n+1
 nu0=float(zs[0][0]['nu0']);coef=float(zs[0][0]['dnu'])/np.sqrt(Ts[0]);X=PchipInterpolator(u,a['y'][:,0]);Tm=PchipInterpolator(u,3000*a['y'][:,1]);dTm=Tm.derivative();H=PchipInterpolator(u,np.log(g['base_h']*2.1842852410855023e-18));v0=next(v for v in states if v['index']==0)
 nH0=v0['nHI']/(1-v0['x'])*np.exp(3*u[0]);Tr0=v0['Tr']*np.exp(u[0]);scale=8*np.pi*nu0**2*coef*np.sqrt(Tm(u[0]))/c**3/(nH0*np.exp(-3*u[0]))*1e-17
 gl,gw=leggauss(12);faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
 K=[]
 for lane,z0 in zip(['signed','joint'],zs):
  vals=[]
  for st,z in zip(states,z0):
   assert np.array_equal(x,z[f'x{n}'])
   den=float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral']);C=-z[f'S{n}']/den;np.fill_diagonal(C,0);assert C.min()>=0;vals.append(C)
  K.append(np.array(vals))
 dk=K[1]-K[0]
 tr=[];meta=[]
 for root,lane in [(P0,'signed'),(Y,'joint')]:
  p=root/'runs'/f'{lane}_{n}';m=load(p/'RESULT.json');z=np.load(p/'TRAJECTORY.npz');assert m['rows'][0]['steps']==3546 and m['source_sha']==sha(srcpath) and m['geometry_sha']==sha(geo) and m['history_sha']==sha(hist) and m['scale_photons_H']==scale
  tr.append((z[f'{n}_responsive_2_u'],z[f'{n}_responsive_2_dy'],z[f'{n}_responsive_2_ledger']));meta.append(m)
 clock,ya,la=tr[0];clock2,yb,lb=tr[1];assert np.array_equal(clock,clock2) and np.array_equal(clock[::2],u)
 ii,jj=np.triu_indices(N,1);dx=x[ii]-x[jj];dkedge=dk[:,ii,jj]
 prior=np.load(D.parent/"r118c4al_adjoint_frequency"/f"DUAL_{n}.npz");assert np.array_equal(prior["clock"],clock);prior_adj=prior["adj"];prior_signed=prior["signed"];W=np.zeros_like(dkedge);score=np.zeros_like(dkedge);sgn=np.zeros_like(dkedge);loc=np.zeros_like(dkedge);znext=np.zeros(N);ixnext=None;out=np.zeros((len(clock)-1,9));adj=np.zeros_like(ya)
 for step in range(len(clock)-2,-1,-1):
  i=step//2;t,t1=clock[step:step+2];dt=t1-t;mid=(t+t1)/2
  T=float(Tm(mid));d=coef*np.sqrt(T);nh=nH0*np.exp(-3*mid);trr=Tr0*np.exp(-mid);phase=8*np.pi*nu0**2*d/c**3/nh/scale;Hf=np.exp(H(mid));j=min(len(Ts)-2,max(0,int(np.searchsorted(Ts,T)-1)));f=(T-Ts[j])/(Ts[j+1]-Ts[j]);fac=nh*(1-X(mid))/Hf
  Cs=[((1-f)*a[j]+f*a[j+1])*fac for a in K]
  m=w*(1+d*v/nu0)**2;zr=np.exp(-h*d*v/(k*T));gg=m.sum(1);pi=(m*zr).sum(1);f0=np.exp(-h*(nu0+d*v)/(k*trr));zz=np.expm1(h*d*v/k*(1/T-1/trr));a0=phase*np.exp(-h*nu0/(k*trr));ar=a0*(m*zr*(zz+f0)/(1-f0)).sum(1)/pi
  speed=nu0/d+faces*(1+.5*float(dTm(mid))/T);rate=speed[:-1]*(1+d*faces[:-1]/nu0)**2/gg;bluefac=speed[-1]*(1+d*faces[-1]/nu0)**2*phase
  P=hats(x,(s['nu']-nu0)/d);em=P@s['emit'][i]/scale;kap=s['sink'][i];bl=bluefac*s['outer'][i,3];kn=P@kap/(gg*phase*scale);ix=int(np.argmax(pi));sumrow=1+dt*kn;sumrow[0]+=dt*rate[0]
  C=Cs[1];L=C/pi[None,:];np.fill_diagonal(L,-L.sum(0));L[np.arange(N-1),np.arange(1,N)]+=rate[1:];L[np.arange(N),np.arange(N)]-=rate+kn;M=np.eye(N)-dt*L;M[ix]=sumrow
  ep=h*d/e;gx=(C*(x[:,None]-x[None,:])).sum(0);grad=dt*ep*gx/pi
  z=prior_adj[step+1];rhs=grad+(carry(znext,ixnext) if ixnext is not None else 0);adj[step+1]=z
  # Realized primal defects, same stable pair action and conservation row.
  rr=[];qq=[]
  for ca,y,led in [(Cs[0],ya,la),(Cs[1],yb,lb)]:
   yn=y[step+1];prev=y[step];ac=ar+yn/pi;F=ca*(ac[None,:]-ac[:,None]);co=F.sum(1);ad=-rate*yn;ad[:-1]+=rate[1:]*yn[1:];ad[-1]+=bl;atom=em-kn*yn
   rr0=yn-prev-dt*(co+ad+atom);rr0[ix]=math.fsum(yn-prev)-dt*(math.fsum(atom)+bl-rate[0]*yn[0]);rr.append(rr0)
   qq.append(dt*ep*.5*np.sum((x[:,None]-x[None,:])*F)-led[step,0])
  ac=ar+ya[step+1]/pi;zd=z.copy();zd[ix]=0.;weights=dt*(ac[jj]-ac[ii])*(zd[ii]-zd[jj]+ep*dx)*scale
  local=dt*(ac[jj]-ac[ii])*ep*dx*scale
  contrib=(Cs[1][ii,jj]-Cs[0][ii,jj])*weights
  for st,wt in [(j,1-f),(j+1,f)]:
   W[st]+=wt*fac*weights;val=wt*fac*dkedge[st]*weights;score[st]+=abs(val);sgn[st]+=val;loc[st]+=abs(wt*fac*dkedge[st]*local)
  dualdef=rhs-M.T@z
  out[step]=[math.fsum(contrib),float(z@(rr[1]-rr[0])*scale),float(dualdef@(yb[step+1]-ya[step+1])*scale),float((lb[step,0]-la[step,0])*scale),float((qq[1]-qq[0])*scale),float(np.sum(abs(contrib))),float(np.linalg.norm(dualdef,np.inf)),float(np.linalg.norm(rr[1]-rr[0],np.inf)),float(dt)]
  znext=z;ixnext=ix
  if step%800==0:print(n,step,'elapsed',time.monotonic()-start,flush=True)
 sums=np.array([math.fsum(out[:,i]) for i in range(out.shape[1])]);recon=float(sums[0]+sums[1]+sums[2]-sums[4]);actual=float(sums[3]);err=abs(recon-actual);assert err<max(1e-15,1e-5*abs(actual)),(n,recon,actual,sums.tolist())
 # Map graph indicators to native parent pairs via closed hat support (may overlap at shared boundaries).
 # Independent local-only ranking included, not used to select.
 bounds=x[::n];pairs=zs[0][0]['pairs'];ranks={}
 for st,sv in enumerate(states):
  r=[]
  for p,q in pairs:
   mask=(x[ii]>=bounds[p])&(x[ii]<=bounds[p+1])&(x[jj]>=bounds[q])&(x[jj]<=bounds[q+1])
   r.append(dict(pair=[int(p),int(q)],gross=float(score[st,mask].sum()),signed=float(sgn[st,mask].sum()),local=float(loc[st,mask].sum())))
  order=sorted(r,key=lambda k:(-k['gross'],k['pair']));local_order=sorted(r,key=lambda k:(-k['local'],k['pair']))
  ranks[sv['name']]=dict(selected=[r['pair'] for r in order[:32]],local_selected=[r['pair'] for r in local_order[:32]],ranked=order,overlap=len({tuple(k['pair']) for k in order[:32]} & {tuple(k['pair']) for k in local_order[:32]}))
 assert np.array_equal(adj,prior_adj)
 np.savez_compressed(D/f"WEIGHT_{n}.npz",clock=clock,edge_i=ii,edge_j=jj,W=W,signed=sgn,x=x,pairs=pairs,state_names=np.array([v["name"] for v in states]))
 result=dict(n=n,steps=len(out),actual_delta=actual,edge_prediction=float(sums[0]),primal_roundoff=float(sums[1]),dual_roundoff=float(sums[2]),ledger_recompute_delta=float(sums[4]),reconstructed=recon,absolute_defect=err,gross=float(sums[5]),cancellation_ratio=abs(sums[0])/max(sums[5],1e-300),state_score_sum=score.sum(axis=1).tolist(),state_names=[s['name'] for s in states],ranks=ranks,seconds=time.monotonic()-start,raw_sha=sha(D/f'WEIGHT_{n}.npz'),inputs={str(root/'runs'/f'{lane}_{n}'/'TRAJECTORY.npz'):sha(root/'runs'/f'{lane}_{n}'/'TRAJECTORY.npz') for root,lane in [(P0,'signed'),(Y,'joint')]},scope='exact finite discrete adjoint on two actual solved fixed-clock histories with explicit residual terms; parent pair mapping heuristic; no continuum bound')
 put(D/f'WEIGHT_{n}.json',result);print({k:v for k,v in result.items() if k!='ranks'},flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
