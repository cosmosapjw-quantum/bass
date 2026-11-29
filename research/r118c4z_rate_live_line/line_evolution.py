"""C2E actual source conductance, nonlinear projected BE time evolution.
Frozen original bath: no calibration of source integrals to new gas T or exterior."""
from pathlib import Path
import sys,json,hashlib
import numpy as np
from scipy.constants import h,k as kb,c
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
D=Path(__file__).resolve().parent;Y=D.parent/'r118c2e_resolved_mixture';sys.path.insert(0,str(Y))
from hat_thermal import project,inverse_be
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 path=Y/'INTEGRATED_SOURCE.npz';S=np.load(path);nu0,dnu,z0=[float(S[k]) for k in ['nu0','dnu','z0']];phase=8*np.pi*nu0**2*dnu/c**3
 R=Path.home()/'Downloads/htt_r109_original_rec/research/r118c4y_physical_owner/physical_updated.npz';rec=np.load(R);Tr=2.7255*np.exp(-rec['u'][0]);Tm=float(rec['y'][0,1]*3000)
 rows=[];arrays={}
 for n in [1,4,8]:
  xx,xq,zr,W,g,z=project(S['bounds'],n,nu0,dnu,z0);N=g.size;K=np.zeros((N,N));g0=g.ravel();energy=xx.ravel()*h*dnu
  for (i,j),q in zip(S['pairs'],S[f'Q{n}']):
   ii=slice(i*(n+1),(i+1)*(n+1));jj=slice(j*(n+1),(j+1)*(n+1));K[ii,jj]+=q
   if i!=j:K[jj,ii]+=q.T
  sym=float(np.max(abs(K-K.T))/np.max(K));assert sym<1e-12 and K.min()>=0;K=(K+K.T)/2;np.fill_diagonal(K,0)
  for name,fs,aq in [('actual_Tr',z0,np.exp(-h*(nu0+dnu*xq)/(kb*Tr))/zr),('controlled_Bose',1.,.3*(1+.15*np.tanh(xq/3)))]:
   # At initial state, actual_Tr uses actual donor radiation temperature, not re-calibrated atomic bath.
   if name=='actual_Tr':f0=np.einsum('inq,iq->in',W,aq*zr/(1-aq*zr))
   else:f0=np.einsum('inq,iq->in',W,aq*zr/(1-aq*zr))
   y0=g0*f0.ravel()/fs;total=y0.sum()
   def act(y):
    f=(fs*y/g0).reshape(g.shape);a=inverse_be(f[...,None],zr,W,z)[...,0];return f.ravel(),a.ravel()
   def flow(y):
    f,a=act(y);L=K*(1+f[:,None])*(1+f[None,:])*(a[None,:]-a[:,None])/(z0*phase*fs);return L
   F0=flow(y0);scale=np.max(np.sum(K,axis=1)/(phase*z0*g0*z.ravel()));tau=.2/scale
   def derivative(t,y):return tau*flow(y).sum(axis=1)
   # Free energy density divided by phase*fs, reference equilibrium fixed by total.
   def feq(a):return np.einsum('inq,iq->in',W,a*zr/(1-a*zr))
   eq=brentq(lambda aa:float(np.sum(g*feq(aa*fs))/fs-total),0.,min(.999/np.max(zr)/fs,1e3),xtol=1e-14)*fs
   def free(y):
    f,a=act(y);aa=a.reshape(g.shape);u=aa[:,:,None]*zr[:,None,:];ue=eq*zr[:,None,:];mask=W>0
    # f log(a/aeq) + integral(log(1-az)-log(1-aeq*z)).
    integ=np.sum(W*(np.log1p(-np.where(mask,u,0.))-np.log1p(-np.where(mask,ue,0.))),axis=2).ravel()
    return float(np.sum(g0*(f*np.log(a/eq)+integ))/fs)
   ref=solve_ivp(derivative,(0.,1.),y0,method='DOP853',rtol=2e-12,atol=1e-14);assert ref.success
   r=ref.y[:,-1];ladder=[]
   for steps in [8,16,32,64]:
    y=y0.copy();e0=free(y);ep=e0;maxrise=0.;outbound=0.;signed=0.
    for j in range(steps):
     hstep=tau/steps;A=flow(y);outbound=max(outbound,float(np.max(hstep*np.maximum(-A,0).sum(axis=1)/y)));v=y+hstep*A.sum(axis=1)
     B=flow(v);outbound=max(outbound,float(np.max(hstep*np.maximum(-B,0).sum(axis=1)/v)));assert outbound<1 and np.min(v)>0
     yn=.5*y+.5*(v+hstep*B.sum(axis=1));assert yn.min()>0
     signed+=hstep*.5*np.sum((A+B)*(energy[:,None]-energy[None,:]))/2
     ef=free(yn);maxrise=max(maxrise,ef-ep);ep=ef;y=yn
    defect=abs(energy@(y-y0)-signed);err=float(np.sum(abs(y-r))/total);assert abs(y.sum()-total)/total<1e-13 and maxrise<1e-11 and defect<1e-30
    ladder.append(dict(steps=steps,l1_relative=err,min_y=float(y.min()),number_relative=float(abs(y.sum()-total)/total),centered_energy_ledger_abs_J_scaled=float(defect),max_free_energy_increase=float(maxrise),free_initial=e0,free_final=ep,positivity_cfl_max=outbound))
   rows.append(dict(resolution=n,nodes=N,case=name,source_symmetry=sym,tau_s=tau,initial_activity=float(act(y0)[1].mean()),ladder=ladder));arrays[f'{n}_{name}_initial']=y0;arrays[f'{n}_{name}_end']=y;arrays[f'{n}_{name}_reference']=r
 o=dict(rows=rows,source_sha=sha(path),actual_history_sha=sha(R),Tr_initial=Tr,Tm_initial=Tm,source_bath_K=3000.,scope='actual C2E positive hat-integrated source nonlinear time evolution at original frozen bath, initial donor radiation T; normalized node masses, no live exterior or recalibrated neutral density or angular kernel')
 (D/'LINE_EVOLUTION.json').write_text(json.dumps(o,indent=2)+'\n');np.savez_compressed(D/'LINE_EVOLUTION.npz',**arrays);print([(r['resolution'],r['case'],r['ladder'][-1]['l1_relative']) for r in rows])
if __name__=='__main__':main()
