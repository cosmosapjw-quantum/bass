"""Actual calibrated source graph, BE-equilibrium-centered increment evolution.
Each Tm has its own Doppler chart. Frozen-state runs, not cosmological-time joins."""
from pathlib import Path
import numpy as np,json,hashlib
from numpy.polynomial.legendre import leggauss
from scipy.constants import h,k,c
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
D=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def project(bounds,n,nu0,dnu,T):
 q,w=leggauss(48);q=(q+1)/2;w=w/2
 x=bounds[:,0,None]+np.diff(bounds,axis=1)*np.arange(n+1)/n
 xx=(x[:,:-1,None]+np.diff(x,axis=1)[:,:,None]*q).reshape(35,-1)
 nu=nu0+dnu*xx;zr=np.exp(-h*dnu*xx/(k*T))
 d=(np.diff(x,axis=1)[:,:,None]*w).reshape(35,-1)*(nu/nu0)**2
 H=np.zeros((35,n+1,n*len(q)))
 for j in range(n):
  H[:,j,j*len(q):(j+1)*len(q)]=d[:,j*len(q):(j+1)*len(q)]*(1-q)
  H[:,j+1,j*len(q):(j+1)*len(q)]=d[:,j*len(q):(j+1)*len(q)]*q
 g=H.sum(2);return x,xx,zr,H/g[:,:,None],g
def main():
 rows=[];arr={};bind=json.loads((D/'SOURCE_BINDING.json').read_text())
 for state in bind['states'][1:]:
  s=np.load(D/state['name']/'INTEGRATED.npz');T=state['T'];Tr=state['Tr'];nu0,dnu,z0=map(float,[s['nu0'],s['dnu'],s['z0']]);phase=8*np.pi*nu0**2*dnu/c**3
  for n in [1,4,8]:
   x,xx,zr,W,g=project(s['bounds'],n,nu0,dnu,T);N=g.size;K=np.zeros((N,N));g0=g.ravel();energy=h*dnu*x.ravel();ix=17*(n+1)
   for (i,j),Q in zip(s['pairs'],s['Q'+str(n)]):
    ii=slice(i*(n+1),(i+1)*(n+1));jj=slice(j*(n+1),(j+1)*(n+1));K[ii,jj]+=Q
    if i!=j:K[jj,ii]+=Q.T
   sy=float(np.max(abs(K-K.T))/K.max());assert sy<1e-12 and K.min()>=0
   K=(K+K.T)/2;np.fill_diagonal(K,0);K/=z0*phase
   for name,fs,Aq in [('actual_Tr',z0,np.exp((h*(nu0+dnu*xx)/k)*(Tr-T)/(T*Tr))),('Bose_control',1.,.3*(1+.15*np.tanh(xx/3)))]:
    def qmean(a):return np.einsum('inq,iq->in',W,a*zr/(1-fs*a*zr))
    q0=np.einsum('inq,iq->in',W,Aq*zr/(1-fs*Aq*zr));total=float(np.sum(g*q0))
    eq=brentq(lambda a:float(np.sum(g*qmean(a))-total),float(Aq.min()*.9999),float(Aq.max()*1.0001),xtol=1e-15)
    den0=1-fs*eq*zr;da=Aq-eq
    # e = represented number deviation from equilibrium; no subtraction of full stocks.
    e0=(g*np.einsum('inq,iq->in',W,da*zr/(den0*(1-fs*Aq*zr)))).ravel()
    eqmass=(g*qmean(eq)).ravel()
    assert abs(e0.sum())<1e-12*total
    def act(e):
     de=(e/g0).reshape(g.shape);a=de/np.einsum('inq,iq->in',W,zr/den0**2)
     for _ in range(9):
      den=den0[:,None,:]-fs*a[:,:,None]*zr[:,None,:];mask=W>0;assert np.min(den[mask])>0
      den=np.where(mask,den,1.)
      v=np.sum(W*a[:,:,None]*zr[:,None,:]/(den0[:,None,:]*den),axis=2)
      dv=np.sum(W*zr[:,None,:]/den**2,axis=2)
      step=(v-de)/dv;a-=step
      if np.max(abs(step))<2e-16*max(np.max(abs(a)),1e-30):break
     return fs*(eqmass+e)/g0,a.ravel()
    def flow(e):
     f,a=act(e);L=K*(1+f[:,None])*(1+f[None,:])*(a[None,:]-a[:,None]);return L
    scale=np.max(K.sum(1)/np.maximum(g0*np.einsum('inq,iq->in',W,zr).ravel(),1e-300));tau=.2/scale
    def rhs(t,d):return tau*flow(e0+d).sum(1)
    sol=solve_ivp(rhs,(0,1),np.zeros_like(e0),rtol=5e-12,atol=1e-22 if name=='actual_Tr' else 1e-15,method='DOP853');assert sol.success
    ref=sol.y[:,-1];ladder=[];f0=flow(e0)
    for steps in [8,16,32,64]:
     delta=np.zeros_like(e0);dt=tau/steps;transfer=0.;es=0.;maxout=0.;minstock=float(np.min(eqmass+e0));max_prod=0.
     for j in range(steps):
      ee=e0+delta;A=flow(ee);f,aa=act(ee);prod=float(np.sum(np.log1p(aa/eq)*A.sum(1)));max_prod=max(max_prod,prod)
      maxout=max(maxout,float(np.max(dt*np.maximum(-A,0).sum(1)/(eqmass+ee))))
      d1=delta+dt*A.sum(1);B=flow(e0+d1)
      maxout=max(maxout,float(np.max(dt*np.maximum(-B,0).sum(1)/(eqmass+e0+d1))))
      assert maxout<1 and np.min(eqmass+e0+d1)>0
      delta+=.5*dt*(A+B).sum(1);minstock=min(minstock,float(np.min(eqmass+e0+delta)));assert minstock>0
      transfer+=.5*dt*(A+B)[ix:,:ix].sum();es+=.25*dt*np.sum((A+B)*(energy[:,None]-energy[None,:]))
     l1=float(np.sum(abs(delta-ref))/max(np.sum(abs(ref)),1e-300))
     ledger=abs(float(delta[ix:].sum())-transfer);edef=abs(float(energy@delta)-es)
     assert abs(delta.sum())<1e-12*max(np.sum(abs(delta)),1e-300) and ledger<1e-12*max(np.sum(abs(delta)),1e-300)
     assert edef<1e-12*max(np.sum(abs(delta*energy)),1e-300) and max_prod<1e-15
     ladder.append(dict(steps=steps,signal_relative=l1,signal_l1=float(abs(delta).sum()),number_relative=float(abs(delta.sum())/max(abs(delta).sum(),1e-300)),exterior_transfer=transfer,exterior_ledger_abs=ledger,energy_J_scaled=es,energy_ledger_abs=edef,min_stock=minstock,max_outflow_fraction=maxout,max_free_energy_derivative=max_prod))
    rows.append(dict(state=state['name'],resolution=n,nodes=N,case=name,tau_s=tau,source_symmetry=sy,activity_eq=eq,initial_deviation_l1=float(abs(e0).sum()),ladder=ladder));arr[f"{state['name']}_{n}_{name}_delta"]=delta;arr[f"{state['name']}_{n}_{name}_ref"]=ref
    print(state['name'],n,name,ladder[-1]['signal_relative'],ladder[-1]['number_relative'],flush=True)
 out=dict(rows=rows,source_binding=sha(D/'SOURCE_BINDING.json'),scope='equilibrium-centered calibrated 35-cell COM graph with live internal core-to-wing exchange on each frozen actual material state; original HyRec physical exterior and evolving grid not coupled')
 (D/'LINE.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');np.savez_compressed(D/'LINE.npz',**arr)
if __name__=='__main__':main()
