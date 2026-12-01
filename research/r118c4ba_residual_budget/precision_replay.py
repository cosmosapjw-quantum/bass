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
def main(n,which):
 global Y,PREV
 OUT=D
 if True:
  Y=D.parent/'r118c4az_gross_rational';PREV=D.parent/'r118c4ay_angular_budget';OUT=Y/'final_dual';assert OUT.is_dir()
 if which=='old':Y,PREV=PREV,Y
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
 prev=PREV/'runs'/f'rebase_{n}';oldmeta=load(prev/'RESULT.json');oldraw=np.load(prev/'TRAJECTORY.npz');yb=oldraw[f'{n}_responsive_2_dy']
 assert np.array_equal(clock,oldraw[f'{n}_responsive_2_u']) and ya.shape==yb.shape
 assert all(oldmeta[key]==meta[key] for key in ['source_sha','geometry_sha','history_sha','scale_photons_H'])
 ii,jj=np.triu_indices(N,1);dx=x[ii]-x[jj];W=np.zeros((len(states),len(ii)));Wmix=np.zeros_like(W);Wh=np.zeros(len(ii));adj=np.zeros_like(ya);znext=np.zeros(N);ixnext=None;res=[];pr=[]

 ld=np.longdouble;sc=ld(scale);xld=x.astype(ld);dxld=xld[ii]-xld[jj];rows=[];ys=[np.zeros(N,dtype=ld)];prevy=ys[0].copy();minstock=float('inf')
 for step in range(len(clock)-1):
  i=step//2;t,t1=clock[step:step+2];dt=t1-t;mid=(t+t1)/2
  T=float(Tm(mid));d=coef*np.sqrt(T);nh=nH0*np.exp(-3*mid);trr=Tr0*np.exp(-mid);phase=8*np.pi*nu0**2*d/c**3/nh/scale;Hf=np.exp(H(mid));j=min(len(Ts)-2,max(0,int(np.searchsorted(Ts,T)-1)));f=(T-Ts[j])/(Ts[j+1]-Ts[j]);fac=nh*(1-X(mid))/Hf
  C=((1-f)*K[j]+f*K[j+1])*fac
  m=w*(1+d*v/nu0)**2;zr=np.exp(-h*d*v/(k*T));gg=m.sum(1);pi=(m*zr).sum(1)
  f0=np.exp(-h*(nu0+d*v)/(k*trr));zz=np.expm1(h*d*v/k*(1/T-1/trr));a0=phase*np.exp(-h*nu0/(k*trr));ar=(m*zr*(zz+f0)/(1-f0)).sum(1)/pi;pref=a0*pi*(1+ar);ar=a0*ar
  speed=nu0/d+faces*(1+.5*float(dTm(mid))/T);rate=speed[:-1]*(1+d*faces[:-1]/nu0)**2/gg;bluefac=speed[-1]*(1+d*faces[-1]/nu0)**2*phase
  P=hats(x,(s['nu']-nu0)/d);em=P@s['emit'][i]/scale;kap=s['sink'][i];bl=bluefac*s['outer'][i,3];kn=P@kap/(gg*phase*scale);ix=int(np.argmax(pi));sumrow=1+dt*kn;sumrow[0]+=dt*rate[0]
  L=C/pi[None,:];np.fill_diagonal(L,-L.sum(0));L[np.arange(N-1),np.arange(1,N)]+=rate[1:];L[np.arange(N),np.arange(N)]-=rate+kn;M=np.eye(N)-dt*L;M[ix]=sumrow;LU=lu_factor(M,check_finite=False)
  Cld=C.astype(ld);pild=pi.astype(ld);arld=ar.astype(ld);rld=rate.astype(ld);kld=kn.astype(ld);eld=em.astype(ld);bld=ld(bl);dtld=ld(dt)
  def act(y):
   ac=arld+y/pild;F=Cld*(ac[None,:]-ac[:,None]);ad=-rld*y;ad[:-1]+=rld[1:]*y[1:];ad[-1]+=bld;at=eld-kld*y
   r=prevy+dtld*(F.sum(1,dtype=ld)+ad+at)-y
   r[ix]=np.sum(prevy-y,dtype=ld)+dtld*(np.sum(at,dtype=ld)+bld-rld[0]*y[0])
   return r,F,ad,at
  y=ya[step+1].astype(ld)
  r,_,_,_=act(y);first=float(np.linalg.norm(r.astype(float)))
  for _ in range(2):
   y+=lu_solve(LU,r.astype(float),check_finite=False).astype(ld)
   r,F,ad,at=act(y)
  den=max(float(np.max(abs(y))),float(np.max(abs(prevy))),1e-300)
  nr=float(abs(np.sum(y-prevy,dtype=ld)-dtld*(np.sum(at,dtype=ld)+bld-rld[0]*y[0]))/max(abs(dtld*(np.sum(at,dtype=ld)+bld-rld[0]*y[0]))+np.sum(abs(y-prevy),dtype=ld),ld(1e-300)))
  ep=ld(h*d/e);ec=dtld*ep*np.sum(dxld*F[ii,jj],dtype=ld)*sc
  en=np.sum(xld*(y-prevy),dtype=ld);ea=dtld*np.sum(xld*at,dtype=ld);ed=dtld*np.sum(xld*ad,dtype=ld);er=float(abs(en-ea-ed-ec/(ep*sc))/max(abs(ea)+abs(ed)+abs(ec/(ep*sc)),ld(1e-300)))
  # y is a departure; original positive reference is strictly positive. Check actual end full stock via temporal fields.
  T1=float(Tm(t1));d1=coef*np.sqrt(T1);nh1=nH0*np.exp(-3*t1);tr1=Tr0*np.exp(-t1);phase1=8*np.pi*nu0**2*d1/c**3/nh1/scale
  m1=w*(1+d1*v/nu0)**2;zr1=np.exp(-h*d1*v/(k*T1));pi1=(m1*zr1).sum(1);f01=np.exp(-h*(nu0+d1*v)/(k*tr1));z1=np.expm1(h*d1*v/k*(1/T1-1/tr1));a01=phase1*np.exp(-h*nu0/(k*tr1));ar1=(m1*zr1*(z1+f01)/(1-f01)).sum(1)/pi1;pref1=a01*pi1*(1+ar1)
  full=pref1.astype(ld)+y;assert np.isfinite(full).all() and min(full)>0;minstock=min(minstock,float(min(full)))
  rows.append([ec,first,float(np.linalg.norm(r.astype(float))),float(np.max(abs(r))/den),nr,er,float(np.linalg.norm((y-ya[step+1]).astype(float)))])
  ys.append(y.copy());prevy=y
  if step%800==0:print('corrected',n,which,step,time.monotonic()-start,flush=True)
 rows=np.array(rows,dtype=ld);tot=np.sum(rows[:,0],dtype=ld);out=D/f"PRECISION_{which}_{n}.npz";np.savez_compressed(out,clock=clock,rows=rows,final=ys[-1],total=np.array(tot,dtype=ld))
 # Preserve full precision decimal representation of independently accumulated total.
 result=dict(n=n,which=which,steps=len(rows),total_decimal=np.format_float_scientific(tot,precision=20,unique=False),old_archived_total=meta['rows'][0]['collision_eV_H'],max_physical_residual=float(np.max(rows[:,3])),max_number_ledger=float(np.max(rows[:,4])),max_energy_ledger=float(np.max(rows[:,5])),min_scaled_stock=minstock,max_state_correction=float(np.max(rows[:,6])),raw_sha=sha(out),source_sha=meta['source_sha'],geometry_sha=meta['geometry_sha'],trajectory_sha=sha(p/'TRAJECTORY.npz'),graph_sha=sha(Y/'rebase/LIFTED.npz'),seconds=time.monotonic()-start,scope='New complete forward correction: each archived state is only initial guess, previous step uses newly corrected longdouble state; exact same frozen coefficients and physical row/energy ledgers, two extended residual corrections with binary64 LU. Not a continuum reference.')
 put(D/f"PRECISION_{which}_{n}.json",result);print(result,flush=True)
if __name__=='__main__':main(int(sys.argv[1]),sys.argv[2])
