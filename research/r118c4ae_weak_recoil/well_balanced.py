"""Exact Planck-reference perturbation evolution on actual donor clock.
Reference is continuous cell-integrated collisionless Planck solution.
Weak/Markov collision and upwind transport applied only to deviation.
"""
from pathlib import Path
import json,hashlib,math,time,importlib.util
import numpy as np
from scipy.constants import h,k,c,e
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4aa_calibrated_source';R=Path.home()/'Downloads/htt_r109_original_rec/research'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
sp=importlib.util.spec_from_file_location('graph',D.parent/'r118c4ad_moving_clock/evolve.py');old=importlib.util.module_from_spec(sp);sp.loader.exec_module(old)
def main():
 hist=R/'r118c4y_physical_owner/physical_updated.npz';geo=R/'r118c4z_spectral_split/JOINED.npz';a=np.load(hist);g=np.load(geo);u=a['u'];assert np.array_equal(u,g['u'])
 b=json.loads((Y/'SOURCE_BINDING.json').read_text());states=b['states'][1:];states.sort(key=lambda r:r['T']);zs=[np.load(D/s['name']/'WEAK.npz') for s in states];qs=[np.load(Y/s['name']/'INTEGRATED.npz') for s in states];Ts=np.array([s['T'] for s in states])
 nu0=float(zs[0]['nu0']);coef=float(zs[0]['dnu'])/np.sqrt(Ts[0]);X=PchipInterpolator(u,a['y'][:,0]);Tm=PchipInterpolator(u,3000*a['y'][:,1]);dTm=Tm.derivative();H=PchipInterpolator(u,np.log(g['base_h']*2.1842852410855023e-18))
 s0=next(s for s in states if s['index']==0);nH0=s0['nHI']/(1-s0['x'])*np.exp(3*u[0]);Tr0=s0['Tr']*np.exp(u[0]);scale=8*np.pi*nu0**2*coef*np.sqrt(Tm(u[0]))/c**3/(nH0*np.exp(-3*u[0]))*1e-17
 rows=[];arr={'u':u};gl,gw=leggauss(12)
 for n in [1,2,4,8]:
  x=zs[0][f'x{n}'];N=len(x);faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
  Ks=[];Es=[]
  for z in zs:
   den=float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral']);S=-z[f'S{n}']/den;np.fill_diagonal(S,0.);Ks.append(S);Es.append(z[f'E{n}']/den)
  for kind in ['graph','weak']:
   KK=Ks if kind=='weak' else [old.assemble(z,n)[1] for z in qs]
   def fields(t):
    T=float(Tm(t));d=coef*np.sqrt(T);nh=nH0*np.exp(-3*t);tr=Tr0*np.exp(-t);phase=8*np.pi*nu0**2*d/c**3/nh/scale;Hf=np.exp(H(t));j=min(len(Ts)-2,max(0,int(np.searchsorted(Ts,T)-1)));s=(T-Ts[j])/(Ts[j+1]-Ts[j]);assert -1e-12<=s<=1+1e-12
    C=((1-s)*KK[j]+s*KK[j+1])*(nh*(1-X(t))/Hf)
    E=((1-s)*Es[j]+s*Es[j+1])*(nh*(1-X(t))/Hf)
    measure=w*(1+d*v/nu0)**2;zr=np.exp(-h*d*v/(k*T));g=measure.sum(1);pi=(measure*zr).sum(1)
    f=np.exp(-h*(nu0+d*v)/(k*tr));z=np.expm1(h*d*v/k*(1/T-1/tr));a0=phase*np.exp(-h*nu0/(k*tr))
    ar=(measure*zr*(z+f)/(1-f)).sum(1)/pi # relative activity minus a0, stable
    pref=a0*pi*(1+ar);speed=nu0/d+faces*(1+.5*float(dTm(t))/T)
    assert min(speed)>0
    rate=speed[:-1]*(1+d*faces[:-1]/nu0)**2/g
    boundary=speed*(1+d*faces/nu0)**2*phase/np.expm1(h*(nu0+d*faces)/(k*tr))
    return C,pi,rate,pref,a0*ar,E,d,boundary
   for stride in [2,1]:
    ids=np.unique(np.r_[np.arange(0,len(u),stride),len(u)-1]);clock=u[ids];dy=np.zeros(N);out=[dy.copy()];led=[];t0=time.monotonic()
    for t,t1 in zip(clock[:-1],clock[1:]):
     dt=t1-t;mid=(t+t1)/2;C,pi,rate,pref,ar,E,d,bnd=fields(mid);prev=dy.copy()
     # Collisionless reference solves the continuum moving-chart equation; discrete
     # advection is applied to the perturbation only. Reference is integrated exactly in cells.
     L=C/pi[None,:];np.fill_diagonal(L,-L.sum(0));L[np.arange(N-1),np.arange(1,N)]+=rate[1:];L[np.arange(N),np.arange(N)]-=rate
     src=(C*(ar[None,:]-ar[:,None])).sum(1);A=np.eye(N)-dt*L;j=int(np.argmax(pi));A[j]=1.;A[j,0]+=dt*rate[0];rhs=prev+dt*src;rhs[j]=math.fsum(prev)
     dy=solve(A,rhs,check_finite=False)
     def act(v):
      ac=ar+v/pi;F=C*(ac[None,:]-ac[:,None]);co=F.sum(1);ad=-rate*v;ad[:-1]+=rate[1:]*v[1:];return co,ad,F,ac
     for _ in range(2):
      co,ad,F,ac=act(dy);rr=prev+dt*(co+ad)-dy;rr[j]=math.fsum(prev-dy)-dt*rate[0]*dy[0];dy+=solve(A,rr,check_finite=False)
     co,ad,F,ac=act(dy);p1=fields(t1)[3];assert min(p1+dy)>0
     # Independent physical collision energy, actual perturbation balance.
     E0=h*d/e*x;ec=dt*.5*np.sum((E0[:,None]-E0[None,:])*F);direct=-dt*h*d/e*math.fsum(E*(ac-ac[j])) if kind=='weak' else ec
     dn=math.fsum(dy-prev);bn=-dt*rate[0]*dy[0];gross=np.sum(abs(dy-prev))+abs(bn)
     nerr=abs(dn-bn)/max(gross,1e-300)
     eerr=abs(E0@(dy-prev)-ec-dt*(E0@ad))/max(abs(ec)+dt*sum(abs(E0*ad)),1e-300)
     led.append([ec,direct,dn,bn,nerr,eerr]);out.append(dy.copy())
    out=np.array(out);led=np.array(led);tag=f'{n}_{kind}_{stride}';arr[tag+'_u']=clock;arr[tag+'_dy']=out;arr[tag+'_ledger']=led
    row=dict(n=n,kind=kind,stride=stride,nodes=N,steps=len(clock)-1,collision_eV_H=float(led[:,0].sum()*scale),direct_eV_H=float(led[:,1].sum()*scale),direct_gross_relative=float(np.sum(abs(led[:,0]-led[:,1]))/np.sum(abs(led[:,1]))),max_number_relative=float(max(led[:,4])),max_energy_relative=float(max(led[:,5])),max_deviation_photons_H=float(np.max(abs(out))*scale),terminal_deviation_photons_H=float(np.sum(out[-1])*scale),seconds=time.monotonic()-t0)
    rows.append(row);print(row,flush=True)
 out=dict(rows=rows,history_sha=sha(hist),geometry_sha=sha(geo),scale_photons_H=scale,scope='source-free actual donor clock, continuous cell-integrated Planck reference, perturbation-only upwind transport, weak/graph collision; not full atomic/exterior transport')
 (D/'BALANCED.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');np.savez_compressed(D/'BALANCED.npz',**arr)
if __name__=='__main__':main()
