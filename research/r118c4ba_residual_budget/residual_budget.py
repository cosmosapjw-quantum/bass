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
 if True:
  Y=D.parent/'r118c4az_gross_rational';PREV=D.parent/'r118c4ay_angular_budget';OUT=Y/'final_dual';assert OUT.is_dir()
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
 dK=[]
 for st,Cn in zip(states,K):
  old=np.load(PREV/'rebase'/st['name']/'EVENT.npz');new=np.load(P0/st['name']/'EVENT.npz')
  assert all(np.array_equal(old[key],new[key]) for key in ['nu0','dnu','z0','temperature','neutral',f'x{n}'])
  den=float(old['z0'])*8*np.pi*float(old['nu0'])**2*float(old['dnu'])/c**3*float(old['neutral'])
  delta=Cn+old[f'S{n}']/den;np.fill_diagonal(delta,0);dK.append(delta[ii,jj])

 olddual=np.load(OUT/f"WEIGHT_{n}.npz");assert np.array_equal(olddual['clock'],clock)
 old_meta=load(OUT/f"WEIGHT_{n}.json");assert old_meta['raw_sha']==sha(OUT/f"WEIGHT_{n}.npz") and old_meta['coarse_trajectory_sha']==sha(p/'TRAJECTORY.npz')
 old_ledger=oldraw[f'{n}_responsive_2_ledger'];ld=np.longdouble
 Kold=[]
 for st,Cn in zip(states,K):
  z=np.load(PREV/'rebase'/st['name']/'EVENT.npz')
  den=float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral'])
  Co=-z[f'S{n}']/den;np.fill_diagonal(Co,0);Kold.append(Co)
 diffK=[a-b for a,b in zip(K,Kold)]
 xld=x.astype(ld);dxld=xld[ii]-xld[jj];xmat=xld[:,None]-xld[None,:];dya=ya.astype(ld)-yb.astype(ld)
 rawrows=[];z0=ld(0);sc=ld(scale)
 for step in range(len(clock)-1):
  i=step//2;t,t1=clock[step:step+2];dt=t1-t;mid=(t+t1)/2
  T=float(Tm(mid));d=coef*np.sqrt(T);nh=nH0*np.exp(-3*mid);trr=Tr0*np.exp(-mid);phase=8*np.pi*nu0**2*d/c**3/nh/scale;Hf=np.exp(H(mid));j=min(len(Ts)-2,max(0,int(np.searchsorted(Ts,T)-1)));f=(T-Ts[j])/(Ts[j+1]-Ts[j]);fac=nh*(1-X(mid))/Hf
  C=((1-f)*K[j]+f*K[j+1])*fac;Co=((1-f)*Kold[j]+f*Kold[j+1])*fac;dc=((1-f)*diffK[j]+f*diffK[j+1])*fac
  m=w*(1+d*v/nu0)**2;zr=np.exp(-h*d*v/(k*T));gg=m.sum(1);pi=(m*zr).sum(1)
  f0=np.exp(-h*(nu0+d*v)/(k*trr));zz=np.expm1(h*d*v/k*(1/T-1/trr));a0=phase*np.exp(-h*nu0/(k*trr))
  # Match temporal.fields multiplication order, not independently rounded coefficient order.
  ar=a0*((m*zr*(zz+f0)/(1-f0)).sum(1)/pi)
  speed=nu0/d+faces*(1+.5*float(dTm(mid))/T);rate=speed[:-1]*(1+d*faces[:-1]/nu0)**2/gg
  P=hats(x,(s['nu']-nu0)/d);kap=s['sink'][i];kn=P@kap/(gg*phase*scale);ix=int(np.argmax(pi));sumrow=1+dt*kn;sumrow[0]+=dt*rate[0]
  L=C/pi[None,:];np.fill_diagonal(L,-L.sum(0));L[np.arange(N-1),np.arange(1,N)]+=rate[1:];L[np.arange(N),np.arange(N)]-=rate+kn;M=np.eye(N)-dt*L;M[ix]=sumrow
  ep=h*d/e;grad=dt*ep*(C*(x[:,None]-x[None,:])).sum(0)/pi
  # Evaluate difference of the archived states without subtracting large energy sums.
  C1=C.astype(ld);DC=C1-Co.astype(ld);dac=dya[step+1]/pi.astype(ld)
  oldac=ar.astype(ld)+yb[step+1].astype(ld)/pi.astype(ld)
  actdiff=oldac[None,:]-oldac[:,None];forced=DC*actdiff
  F=forced+C1*(dac[None,:]-dac[:,None])
  goal=ld(dt)*ld(ep)*np.sum(dxld*F[ii,jj],dtype=ld)*sc
  direct=ld(dt)*ld(ep)*np.sum(dxld*forced[ii,jj],dtype=ld)*sc
  ad=-(rate.astype(ld)+kn.astype(ld))*dya[step+1];ad[:-1]+=rate[1:].astype(ld)*dya[step+1,1:]
  rphys=dya[step]+ld(dt)*(F.sum(1,dtype=ld)+ad)-dya[step+1]
  sumres=np.sum(dya[step]-dya[step+1],dtype=ld)-ld(dt)*(kn.astype(ld)@dya[step+1]+ld(rate[0])*dya[step+1,0])
  rphys[ix]=sumres
  force=ld(dt)*forced.sum(1,dtype=ld);force[ix]=0.
  carryprev=dya[step].copy();carryprev[ix]=np.sum(dya[step],dtype=ld)
  ralg=carryprev+force-M.astype(ld)@dya[step+1]
  z=olddual['adj'][step+1].astype(ld);zd=z.copy();zd[ix]=0.
  # Direct and dual goal evaluation for actual rounded graph differences.
  qmix=direct+sc*(z@force)
  qinterp=ld(dt)*sc*np.sum((dc[ii,jj].astype(ld)*actdiff[ii,jj])*(zd[ii]-zd[jj]+ld(ep)*dxld),dtype=ld)
  g_alg=direct+sc*(grad.astype(ld)@dya[step+1])
  wres=-(z@ralg)*sc;wphys=-(z@rphys)*sc
  ledger_diff=(ld(la[step,0])-ld(old_ledger[step,0]))*sc
  # Separate numerical source of discrepancy in algebraic goal versus edge goal.
  rawrows.append([ledger_diff,goal,g_alg,qmix,qinterp,wres,wphys,abs(wres),np.linalg.norm(ralg.astype(float)),np.linalg.norm(rphys.astype(float)),float(np.max(abs(dya[step+1])))])
  if step%800==0:print('residual',n,step,time.monotonic()-start,flush=True)
 arr=np.asarray(rawrows,dtype=ld);sums=np.sum(arr[:,:8],axis=0,dtype=ld)
 gap=ld(meta['rows'][0]['collision_eV_H'])-ld(oldmeta['rows'][0]['collision_eV_H'])
 observed=ld(old_meta['exact_mixed_prediction']);delta_goal=ld(old_meta['incremental_goal'])
 ledger,edge,alg,mix,interp,res,phys,gross=sums
 # Telescoping exact finite algebraic identity subject to stored dual roundoff.
 closure=alg-mix-res
 assert abs(closure)<ld(1e-19)+ld(1e-6)*max(abs(res),ld(1e-30)),(n,float(closure),float(res))
 terms=dict(raw_gap=float(gap),archived_ledger_fsum_gap=float(ledger),extended_edge_gap=float(edge),algebraic_goal_gap=float(alg),actual_rounded_mixed=float(mix),interpolated_mixed=float(interp),stored_mixed=float(observed),stored_incremental=float(delta_goal),weighted_algebraic_residual=float(res),weighted_physical_residual=float(phys),weighted_gross_residual=float(gross),raw_sum_roundoff=float(gap-ledger),ledger_evaluation_gap=float(ledger-edge),edge_vs_assembled_goal=float(edge-alg),coefficient_interpolation_gap=float(mix-interp),mixed_evaluation_gap=float(interp-observed),closure_defect=float(closure),raw_gate_pass=bool(abs(gap-observed)<=max(1e-17,1e-4*abs(gap))),residual_corrected_algebraic_gap=float(alg-res),corrected_vs_stored_mixed=float(alg-res-observed))
 np.savez_compressed(D/f"RESIDUAL_{n}.npz",clock=clock,columns=np.array(['ledger','edge','algebraic','mix_actual','mix_interp','weighted_residual','weighted_physical_residual','gross_residual','norm_alg','norm_phys','max_delta_y']),rows=arr)
 put(D/f"RESIDUAL_{n}.json",dict(n=n,steps=len(arr),terms=terms,scope='Actual archived AY/AZ fixed-owner binary64 coefficient and stock histories. Extended difference and residual-weighted goal identity, not a new full precision trajectory or replacement of original gate.',longdouble_mantissa=np.finfo(ld).nmant,previous_sha=sha(prev/'TRAJECTORY.npz'),current_sha=sha(p/'TRAJECTORY.npz'),dual_sha=sha(OUT/f"WEIGHT_{n}.npz"),raw_sha=sha(D/f"RESIDUAL_{n}.npz"),seconds=time.monotonic()-start))
 print(terms,flush=True)
if __name__=='__main__':main(int(sys.argv[1]))
