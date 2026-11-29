"""Actual accepted C4Y retarded scalar atomic-source replay; gas and geometry prescribed."""
from pathlib import Path
import numpy as np,sys,json,hashlib,time,importlib.util,inspect
from scipy.interpolate import CubicSpline
from scipy.constants import h,k,e
from numpy.polynomial.legendre import leggauss,legval
from dataclasses import replace
from copy import copy
from types import SimpleNamespace
D=Path(__file__).resolve().parent;R=Path.home()/'Downloads/htt_r109_original_rec/research';Y=R/'r118c4y_physical_owner';B=D.parent/'r118c4ae_weak_recoil'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
sys.path.insert(0,str(Y));spec=importlib.util.spec_from_file_location('c4af_owner',Y/'absolute_updated.py');m0=importlib.util.module_from_spec(spec);spec.loader.exec_module(m0)
ss=inspect.getsource(m0.affine).replace('return float(gas[0]),o,float(res)','return float(gas[0]),o,float(res),r,v,gamma')
ns=dict(vars(m0));exec(compile(ss,'affine_capture','exec'),ns);capture=ns['affine']
def main():
 t0=time.monotonic();c=m0.context(128);ref=Y/'physical_updated.npz';z=np.load(ref);he=z['u'];gas=z['y'];N=len(he)-1;fullhe=np.load(R/'r118c4h_goal_adjoint/goal_q3_128_-0.5.npz')['he'];assert np.array_equal(he,fullhe)
 c.v=np.stack([np.interp(fullhe,c.he,c.v[:,j]) for j in range(c.v.shape[1])],axis=1);c.he=fullhe
 phys=Y/'PHYSICAL2.npz';g=np.load(phys);assert np.array_equal(g['u'],he);geo=R/'r118c4z_spectral_split/JOINED.npz';gg=np.load(geo);assert np.array_equal(gg['u'],he) and sha(phys)==json.loads((Y/'physical_updated.json').read_text())['physical_sha'];geometry_gap=float(np.max(abs(g['base_h']/gg['base_h']-1)))
 sh=CubicSpline(he,g['base_S'],axis=0);hh=CubicSpline(he,np.log(g['base_h']));c1=copy(c);c1.clock=SimpleNamespace(S=lambda u:-.5*c.clock.S(u) if u<he[0] else sh(u))
 m=m0.Map(c1,1.);G=m0.Graph(c);A=np.zeros((N,c.nr,314,7));gl,gw=leggauss(5);H=lambda u:np.exp(hh(u))*2.1842852410855023e-18
 E=c.tab.energy_eV;owner=np.load(R/'r118c4ab_owner_decomposition/OWNERS.npz');nu=owner['nu'];ids=np.arange(136,144);vi=np.r_[np.arange(40),np.arange(41,81)]
 q=np.load(B/'state0/WEAK.npz');nu0=float(q['nu0']);coef=float(q['dnu'])/np.sqrt(float(q['temperature']))
 emit=[];sink=[];net=[];native_occ=[];minpos=1e100;rootmax=0.;matrix=0.;lim=[];line=[];outer=[];dbmax=0.;source_error=0.
 for i,right in enumerate(he[1:],1):
  left=he[i-1];du=right-left;mid=(left+right)/2;U=m.mom3(i,left,right,A)
  for t,wt in zip(gl,gw):
   f=(t+1)/2;u=left+du*f;R0=m.t(u)-(u-c.lr);bb=m0.p._planck_difference(c.ef[None,:]/(m0.p.KB_NATIVE_EV_K*c.model.tcmb0_K*np.exp(-u)),R0)
   for k0 in range(5):U[k0]+=wt/2*bb*f**k0
  W=np.einsum('kjm,mrc->kjrc',m0.L,U);O=0.;F=0.;em=0.;ab=0.;nt=0.;va=0.;lin=0.
  for j,u in enumerate([left,mid,right]):
   f=j/2;yy=(1-f)*gas[i-1]+f*gas[i];T=yy[1]*3000;Q,_=G.graph(T,'wide');off,s=m0.populate(replace(c.model,H=H(u)),z=np.expm1(-u),xHII=yy[0],xe=yy[0],Tm_K=T,incoming_virtual=c.zero[:311],incoming_lyman=c.zero[311:],Q=Q)
   a,w=m.state(u);ff,o,rr,r,v,gamma=capture(s,off,a,w,W[:,j],m0.mass[:,j]);O+=o;F+=ff;matrix=max(matrix,rr)
   qv=np.zeros(311);qv[100:180]=Q[vi,40];diff=np.zeros(311);diff[100:180]=-Q[vi,vi];At=s.Tvr.T.copy();At[:,1]+=qv
   gatom=gamma-diff;assert min(gatom[ids])>0
   src=-At@r[:,0];loss=gatom*v[:,0];Ft=src-loss
   full=-s.Tvr.T@r[:,0]-off@v[:,0]-gamma*v[:,0];dv=Q@np.r_[v[100:140,0],r[1,0],v[140:180,0]];Fdiff=np.zeros(311);Fdiff[100:180]=dv[vi]
   err=np.linalg.norm((Ft+Fdiff-full)[ids])/max(np.linalg.norm(full[ids]),1e-300);source_error=max(source_error,float(err))
   em+=src[ids]/H(u);ab+=gatom[ids]*(1-yy[0])*m0.mass[0,j]/H(u);nt+=Ft[ids]/H(u);va+=v[ids,0]/(1-yy[0])
   lya=m0.fs.LYA_FACT_CM3*H(u)/(s.nH_cgs*(1-yy[0]));lin+=lya*(r[1,0]-3*(1-yy[0])*np.sum(w*a*W[0,j,:,311]))/H(u)
  rootmax=max(rootmax,abs(gas[i,0]-gas[i-1,0]-du*F));fr=1/np.expm1(E/(m0.p.KB_NATIVE_EV_K*c.model.tcmb0_K*np.exp(-right)));co,ls,mi=m0.reconstruct(O,fr);A[i-1]=co;minpos=min(minpos,mi);lim.extend([i,*q] for q in ls)
  emit.append(em);sink.append(ab);net.append(nt);native_occ.append(va);line.append(lin)
  if i%256==0:print('replay',i,'root',rootmax,'source',source_error,flush=True)
 assert rootmax<1e-13 and matrix<1e-10 and minpos>0 and source_error<1e-8
 terminal=np.linalg.norm(A[-1]-z['last'])/np.linalg.norm(z['last']);assert terminal<1e-6,terminal
 # Actual exterior upstream outgoing history, at moving blue face. Retarded characteristic
 # uses native ray map; scalar consumer takes angular-average distortion, not full anisotropic transport.
 for i,(l,r) in enumerate(zip(he[:-1],he[1:])):
  u=(l+r)/2;T=(gas[i,1]+gas[i+1,1])*1500;wid=coef*np.sqrt(T);face=nu0+21.25*wid;j=np.searchsorted(nu,face);assert 0<j<len(nu)
  delay=np.log(nu[j]/face);tt=np.array([g(f(u)-delay) for f,g in zip(m.f,m.g)]);assert np.all(tt<u) and np.isfinite(tt).all()
  _,w=m.state(u);before=tt<he[0];k0=np.clip(np.searchsorted(he,tt,side='right')-1,0,N-1);q0=2*(tt-he[k0])/(he[k0+1]-he[k0])-1
  dep=np.array([legval(q0[k],A[k0[k],k,j]) if not before[k] else 0. for k in range(c.nr)])
  # Propagated reference blackbody difference along the actual characteristic.
  zr=h*face/(k*c.model.tcmb0_K*np.exp(-u));shift=tt-(u-delay)
  plan=m0.p._planck_difference(np.full(c.nr,zr),shift)
  vv=dep+plan;assert np.all(vv+1/np.expm1(zr)>0)
  outer.append([u,face,j,float(w@vv),float(w@dep),float(w@plan),float(np.min(tt)),float(np.max(tt))])
 a=np.array(emit);b=np.array(sink);nt=np.array(net);o=np.array(outer);assert np.isfinite(a).all() and np.all(b>0)
 out=dict(steps=N,root_max=rootmax,matrix_max=matrix,terminal_outgoing_relative=float(terminal),min_positive=float(minpos),limiter_count=len(lim),source_decomp_relative=source_error,source_integral=float(np.diff(he)@nt.sum(1)),line_current_integral=float(np.diff(he)@np.array(line)),exterior_min=float(o[:,3].min()),exterior_max=float(o[:,3].max()),history_sha=sha(ref),geometry_sha=sha(phys),joined_sha=sha(geo),joined_H_relative_gap=geometry_gap,owner_sha=sha(Y/'absolute_updated.py'),seconds=time.monotonic()-t0,scope='prescribed accepted gas replay, exact native virtual atomic departure decomposition, blue-face upstream retarded angular-mean distortion; centre line current retained separately; no autonomous BASS to REC feedback')
 (D/'SOURCE.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(D/'SOURCE.npz',u=he,gas=gas,nu=nu[ids],emit=a,sink=b,net=nt,proxy_occ=np.array(native_occ),line=np.array(line),outer=o,last=A[-1],limits=np.array(lim));print(out,flush=True)
if __name__=='__main__':main()
