"""Actual donor-clock moving Doppler chart, dilute scalar KHW + redshift.
Prescribed Planck blue boundary, no atomic emission or autonomous matter feedback.
Number and centered-energy ledgers in represented finite-volume system.
"""
from pathlib import Path
import json,hashlib,time,math
import numpy as np
from scipy.constants import h,k,c,e
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4aa_calibrated_source';R=Path.home()/'Downloads/htt_r109_original_rec/research'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def assemble(z,n):
 xx=(z['bounds'][:,0,None]+np.diff(z['bounds'],axis=1)*np.arange(n+1)/n).ravel();x,i=np.unique(xx,return_inverse=True);K=np.zeros((len(xx),len(xx)))
 for (a,b),q in zip(z['pairs'],z[f'Q{n}']):
  aa=slice(a*(n+1),(a+1)*(n+1));bb=slice(b*(n+1),(b+1)*(n+1));K[aa,bb]+=q
  if a!=b:K[bb,aa]+=q.T
 C=np.zeros((len(x),len(x)));np.add.at(C,(i[:,None],i[None,:]),K);C=(C+C.T)/2;np.fill_diagonal(C,0.)
 ph=8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3
 return x,C/(float(z['z0'])*ph*float(z['neutral']))
def main():
 hist=R/'r118c4y_physical_owner/physical_updated.npz';geom=R/'r118c4z_spectral_split/JOINED.npz';a=np.load(hist);g=np.load(geom);u=a['u'];assert np.array_equal(u,g['u'])
 b=json.loads((Y/'SOURCE_BINDING.json').read_text());assert sha(hist)==b['history_sha']
 states=b['states'][1:];zs=[np.load(Y/s['name']/'INTEGRATED.npz') for s in states];Ts=np.array([s['T'] for s in states]);order=np.argsort(Ts);Ts=Ts[order];zs=[zs[i] for i in order]
 nu0=float(zs[0]['nu0']);coef=float(zs[0]['dnu'])/np.sqrt(Ts[0]);assert all(float(z['nu0'])==nu0 for z in zs)
 X=PchipInterpolator(u,a['y'][:,0]);Tm=PchipInterpolator(u,3000*a['y'][:,1]);dTm=Tm.derivative();H=PchipInterpolator(u,np.log(g['base_h']*2.1842852410855023e-18))
 nH0=states[0]['nHI']/(1-states[0]['x'])*np.exp(3*u[0]);Tr0=states[0]['Tr']*np.exp(u[0]);scale=8*np.pi*nu0**2*coef*np.sqrt(Tm(u[0]))/c**3/(nH0*np.exp(-3*u[0]))*1e-17
 rows=[];arr={'u':u};t0=time.monotonic()
 for n in [1,2,4,8]:
  x,K=assemble(zs[0],n);Ks=[K]+[assemble(z,n)[1] for z in zs[1:]];N=len(x);faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];dx=np.diff(faces)
  def fields(t):
   T=float(Tm(t));T=min(Ts[-1],max(Ts[0],T));d=coef*np.sqrt(T);nh=nH0*np.exp(-3*t);tr=Tr0*np.exp(-t);ph=8*np.pi*nu0**2*d/c**3;Hf=np.exp(H(t));j=min(len(Ts)-2,max(0,int(np.searchsorted(Ts,T)-1)));s=(T-Ts[j])/(Ts[j+1]-Ts[j]);assert 0<=s<=1
   C=((1-s)*Ks[j]+s*Ks[j+1])*(nh*(1-X(t))/Hf)
   # g is positive integral of phase density on dual cells, analytic polynomial.
   l=faces[:-1];r=faces[1:];Dnu=d/nu0
   gg=dx*(1+Dnu*(l+r)+Dnu**2*(l*l+l*r+r*r)/3)
   pi=gg*np.exp(-h*d*x/(k*T))
   v=nu0/d+faces*(1+.5*float(dTm(t))/T);assert min(v)>0
   fac=(1+Dnu*faces)**2
   rate=v[:-1]*fac[:-1]/gg
   blue=v[-1]*fac[-1]*ph/nh/scale/np.expm1(h*(nu0+d*faces[-1])/(k*tr))
   eq=ph/nh/scale*gg/np.expm1(h*(nu0+d*x)/(k*tr))
   return C,pi,rate,blue,eq,d,gg,ph/nh
  _,_,_,_,yinit,di,_,_=fields(u[0])
  def run(stride,balanced):
   ids=np.unique(np.r_[np.arange(0,len(u),stride),len(u)-1]);clock=u[ids];y=yinit.copy();out=[y.copy()];ledger=[];errmax=0.;linmax=0.;eqerr=0.;occmax=0.;ts=time.monotonic()
   for t0,t1 in zip(clock[:-1],clock[1:]):
    dt=t1-t0;mid=(t1+t0)/2;C,pi,rate,blue,eq,d,g,phase=fields(mid);g0=y.copy()
    # column-conservative graph in y, positive off-diagonal; redflow sink.
    L=C/pi[None,:];np.fill_diagonal(L,-L.sum(0));L[np.arange(N-1),np.arange(1,N)]+=rate[1:];L[np.arange(N),np.arange(N)]-=rate
    A=np.eye(N)-dt*L;b=g0.copy();b[-1]+=dt*blue
    # Conservative summed row avoids cancellation from O(1e8) collision diagonals.
    j=int(np.argmax(pi));AB=A.copy();rhs=b.copy()
    if balanced:AB[j]=1.;AB[j,0]+=dt*rate[0];rhs[j]=math.fsum(b)
    y=solve(AB,rhs,check_finite=False)
    assert np.min(y)>0 and np.isfinite(y).all()
    def actual(y):
     aa=y/pi;flux=C*(aa[None,:]-aa[:,None]);co=flux.sum(1);ad=-rate*y;ad[:-1]+=rate[1:]*y[1:];ad[-1]+=blue
     return co,ad,flux
    # Iterative correction using pairwise antisymmetric actual collision increments.
    if balanced:
     for rep in range(2):
      co,ad,_=actual(y);rr=g0+dt*(co+ad)-y;rr[j]=math.fsum(g0)-math.fsum(y)+dt*(blue-rate[0]*y[0])
      delta=solve(AB,rr,check_finite=False);y+=delta
      if np.max(abs(delta))<2e-15*np.max(abs(y)):break
    co,ad,flux=actual(y);rr=y-g0-dt*(co+ad);linmax=max(linmax,float(np.max(abs(rr))/np.max(abs(y))))
    dn=math.fsum(y-g0);nb=dt*(blue-rate[0]*y[0]);ng=dt*(blue+rate[0]*y[0])
    # Centered frequency energy in eV/H, moving-coordinate and collision source separate.
    d0=coef*np.sqrt(float(Tm(t0)));d1=coef*np.sqrt(float(Tm(t1)));E0=h*d0/e*x;E1=h*d1/e*x
    deltaE=math.fsum(E1*(y-g0)+(E1-E0)*g0)
    boundary=dt*(E1[-1]*blue-E1[0]*rate[0]*y[0]);drift=dt*math.fsum((E1[:-1]-E1[1:])*rate[1:]*y[1:])
    # Pair action energy from unordered pair to avoid summing large canceling flux.
    ec=dt*.5*np.sum((E1[:,None]-E1[None,:])*flux);move=math.fsum((E1-E0)*g0)
    er=deltaE-boundary-drift-ec-move;esc=abs(boundary)+abs(drift)+abs(ec)+abs(move)
    nr=abs(dn-nb)/max(ng,1e-300);ee=abs(er)/max(esc,1e-300);errmax=max(errmax,nr,ee)
    occmax=max(occmax,float(max(y*scale/(phase*g))))
    ledger.append([dn,nb,ng,deltaE,boundary,drift,ec,move,nr,ee]);out.append(y.copy())
   A0=np.array(out);L0=np.array(ledger);assert np.all(A0>0)
   # Actual small linear solution: no clipped/floored states.
   assert errmax<2e-6,(n,stride,balanced,errmax,linmax)
   obs=np.c_[A0.sum(1),A0@x,A0@(x*x)]
   result=dict(n=n,nodes=N,stride=stride,balanced=balanced,steps=len(clock)-1,seconds=time.monotonic()-ts,terminal=obs[-1].tolist(),min_stock=float(A0.min()),max_occupation=occmax,max_ledger_relative=errmax,max_local_scaled_residual=linmax,number_ledger_max=float(max(L0[:,8])),energy_ledger_max=float(max(L0[:,9])),integrated_centered_collision_eV_H=float(L0[:,6].sum()*scale))
   tag=f'{n}_{stride}_{int(balanced)}';arr[tag+'_u']=clock;arr[tag+'_y']=A0;arr[tag+'_ledger']=L0;arr[tag+'_obs']=obs;print(result,flush=True);return result,obs
  arr[f'{n}_x']=x
  a4,o4=run(4,True);a2,o2=run(2,True);a1,o1=run(1,True);ad,od=run(2,False)
  a1['stride2_terminal_relative']=(abs(o2[-1]-o1[-1])/np.maximum(abs(o1[-1]),1e-300)).tolist()
  a2['stride4_terminal_relative']=(abs(o4[-1]-o2[-1])/np.maximum(abs(o2[-1]),1e-300)).tolist()
  ad['balanced_same_grid_terminal_relative']=(abs(od[-1]-o2[-1])/np.maximum(abs(o2[-1]),1e-300)).tolist()
  rows.extend([a4,a2,a1,ad])
 out=dict(rows=rows,history_sha=sha(hist),geometry_sha=sha(geom),binding_sha=sha(Y/'SOURCE_BINDING.json'),kernels={s['name']:sha(Y/s['name']/'INTEGRATED.npz') for s in states},scale_photons_H=scale,seconds=time.monotonic()-t0,scope='actual prescribed donor history, dilute scattering and conservative moving chart redshift; Planck incoming boundary, no atomic sources or autonomous gas coupling; finite volume convergence not continuum certified')
 (D/'EVOLVE.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');np.savez_compressed(D/'EVOLVE.npz',**arr)
if __name__=='__main__':main()
