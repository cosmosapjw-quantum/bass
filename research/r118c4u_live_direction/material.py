"""Actual accepted H/He EOS and energy ledger cross-block audit, no live chemistry partials."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path(__file__).resolve().parent;R=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';ld=np.longdouble
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(a):return float(np.sqrt(np.sum(abs(a)**2,dtype=ld)))
def rel(a,b):return norm(a-b)/max(norm(b),1e-300)
def main():
 tags=[0.,-.01,.01,-.003,.003];h={p:np.genfromtxt(D/f'shear{p:+g}_history.csv',names=True,delimiter=',',dtype=ld) for p in tags};e={p:np.genfromtxt(D/f'shear{p:+g}_external.csv',names=True,delimiter=',',dtype=ld) for p in tags};a0=e[0.];r0=h[0.];f=ld('.2454')/(4*(1-ld('.2454')));chi=np.array([ld('13.598434599702'),ld('24.587389011')*f,(ld('24.587389011')+ld('54.41776'))*f]);rho0=3*ld('299792458')**2*ld('2.1842852410855023e-18')**2/(8*ld(np.pi)*ld('6.67430e-11'));fac=a0['nh_m3']*ld('1.602176634e-19')/rho0
 fr=lambda t:np.stack([t[k] for k in ['xHII','xHeII','xHeIII']],axis=1);coeff=np.array([1,f,2*f],dtype=ld);base_ne=a0['nh_m3']*(fr(r0)@coeff);base_b=fr(r0)@chi;assert rel(base_ne,a0['ne_m3'])<1e-12 and rel(base_b,a0['binding'])<1e-12
 fields=['Pxx','Pyy','Pzz','Pxy','Pxz','Pyz'];gasJ=np.zeros((len(a0),9,4),dtype=ld);gasJ[:,0,:3]=fac[:,None]*chi;gasJ[:,0,3]=fac;gasJ[:,1:4,3]=fac[:,None]*ld(2)/3;gasJ[:,7,:3]=a0['nh_m3'][:,None]*coeff # output rho,P6,ne,photon
 rows=[];arr={'EOS_crossblock':gasJ,'fac':fac,'base_ne':base_ne,'base_binding':base_b}
 for ep in [.01,.003]:
  a,b=e[ep],e[-ep];x,y=h[ep],h[-ep];eps=2*ld(str(ep));d=lambda k:(a[k]-b[k])/eps;dx=(fr(x)-fr(y))/eps;dw=d('thermal');db=dx@chi;dne=a0['nh_m3']*(dx@coeff);J=np.einsum('nij,nj->ni',gasJ,np.c_[dx,dw]);dp=np.stack([d('prim_'+k)+d('cool_'+k)+d('spec_'+k) for k in fields],axis=1)*fac[:,None]+J[:,1:7];drho=fac*(d('primary')+dw+db-d('source_u')+d('cool')+d('spec'));dwork=-fac*(d('thermal_work')+d('photon_work')+d('boundary_u')+d('secondary_work'));direct=d('rho_owner');r=dict(eps=ep,eos_ne_relative=rel(dne,d('ne_m3')),binding_relative=rel(db,d('binding')),pressure_relative=rel(dp,np.stack([d('owner_'+k) for k in fields],axis=1)),density_direct_norm=norm(direct),density_decomposed_norm=norm(drho),work_norm=norm(dwork),direct_vs_work_abs=norm(direct-dwork),decomposed_vs_work_abs=norm(drho-dwork),direct_vs_work_relative=rel(direct,dwork),density_cancellation_ratio=norm(d('primary')*fac)+norm(dw*fac)+norm(db*fac)+norm(d('source_u')*fac)+norm(d('cool')*fac)+norm(d('spec')*fac));rows.append(r);arr[f'{ep:g}_gas_input']=np.c_[dx,dw];arr[f'{ep:g}_gas_output']=J;arr[f'{ep:g}_rho']=np.stack([direct,drho,dwork]);arr[f'{ep:g}_pressure']=dp;print(json.dumps(r),flush=True)
 out=dict(rows=rows,source_hash={f:sha(R/f) for f in ['instrumented_bridge.rs','instrumented_driver.rs']},baseline_ne_relative=rel(base_ne,a0['ne_m3']),baseline_binding_relative=rel(base_b,a0['binding']),scope='actual accepted 5 H/He gas EOS and binding cross-block at fixed a, radiation and ledger; analytic local gas contribution and measured finite source directions. Density cancellation explicitly retained; not a chemistry evolution Jacobian.')
 np.savez_compressed(D/'MATERIAL.npz',**arr);(D/'MATERIAL.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
