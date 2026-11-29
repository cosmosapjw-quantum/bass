"""Actual matched snapshot scalar graph with physical-Hz packet transfer.
Nodal overlap restriction, prescribed native atomic source and blue boundary;
red outflow responds to local stock. Not a complete native/COM owner swap."""
from pathlib import Path
import numpy as np,json,hashlib,math,time
from scipy.constants import h,k,c,e
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;H=Path.home();Y=D.parent/'r118c4aa_calibrated_source';R=H/'Downloads/htt_r109_original_rec/research/r118c4ab_owner_decomposition'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(x,y):return float(np.linalg.norm(x-y)/max(np.linalg.norm(y),1e-300))
def write(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def xgrid(bounds,n):return (bounds[:,0,None]+np.diff(bounds,axis=1)*np.arange(n+1)/n).ravel()
def weights(x,nu0,wid):
 q,w=leggauss(8);q=(q+1)/2;w=w/2
 dx=np.diff(x);assert dx.min()>0
 v=x[:-1,None]+dx[:,None]*q
 mass=dx[:,None]*w*(1+wid*v/nu0)**2
 g=np.zeros(len(x));g[:-1]+=mass@(1-q);g[1:]+=mass@q
 return g
def transfer(src,dst):
 # Physical coordinate (centered Hz units). Outside packets retain exact position.
 outside=(src<dst[0])|(src>dst[-1])
 extended=np.unique(np.r_[dst,src[outside]]);P=np.zeros((len(extended),len(src)))
 for i,v in enumerate(src):
  j=int(np.searchsorted(extended,v))
  if j<len(extended) and extended[j]==v:P[j,i]=1.;continue
  assert 0<j<len(extended)
  q=(v-extended[j-1])/(extended[j]-extended[j-1]);P[j-1:j+1,i]=[1-q,q]
 assert P.min()>=0 and np.max(abs(P.sum(0)-1))<1e-15
 assert np.max(abs(extended@P-src))<2e-13
 return extended,P,outside
def remap():
 b=json.loads((Y/'SOURCE_BINDING.json').read_text());rows=[];arrays={}
 for s,t in zip(b['states'][1:-1],b['states'][2:]):
  a=np.load(Y/s['name']/'INTEGRATED.npz');z=np.load(Y/t['name']/'INTEGRATED.npz');nu0=float(a['nu0']);wid=float(a['dnu']);wid1=float(z['dnu'])
  assert float(z['nu0'])==nu0
  for n in [1,2,4,8]:
   x=np.unique(xgrid(a['bounds'],n));q=x*wid1/wid
   g=weights(x,nu0,wid);f=1/np.expm1(h*(nu0+wid*x)/(k*s['Tr']));N=g*f
   ext,P,outside=transfer(x,q);new=P@N;E=x@N;scale=float(abs(x*N).sum())
   rn=abs(new.sum()-N.sum())/N.sum();re=abs(ext@new-E)/scale;wrong=abs(q@N-E)/scale
   assert max(rn,re)<1e-13
   tag=f"{s['name']}_{t['name']}_{n}";arrays[tag+'_map']=P;arrays[tag+'_new']=new;arrays[tag+'_coords']=ext;arrays[tag+'_source']=N
   rows.append(dict(source=s['name'],target=t['name'],n=n,source_nodes=len(x),target_nodes=len(q),spill_nodes=int(outside.sum()),spill_number_fraction=float(N[outside].sum()/N.sum()),number_relative=float(rn),centered_energy_relative=float(re),equal_index_centered_energy_error=float(wrong),source_sha=sha(Y/s['name']/'INTEGRATED.npz'),target_sha=sha(Y/t['name']/'INTEGRATED.npz')))
 write(D/'REMAP.json',dict(rows=rows,scope='actual temperature-dependent charts, positive donor Planck initialization; representation-only remap, no cosmological propagation'))
 np.savez_compressed(D/'REMAP.npz',**arrays)
def main(fixed=None):
 from measure import hat_stock
 j=json.loads((R/'OWNERS.json').read_text());s=np.load(D.parent/'r118c4ab_chart_coupling/native_snapshot/INTEGRATED.npz');z=np.load(R/'OWNERS.npz')
 nu0,wid,z0,T=map(float,[s['nu0'],s['dnu'],s['z0'],s['temperature']]);assert T==j['Tm'] and float(s['neutral'])==j['nHI_m3']
 Hf=j['H'];nh=j['nH_m3'];phase=8*np.pi*nu0**2*wid/c**3
 red,blue=[(j['boundary'][u]-nu0)/wid for u in ['red_Hz','blue_Hz']]
 # Include exact native face occupations in interpolation. Positive log-linear closure,
 # not an assertion that source spikes identify the continuous photon spectrum.
 xx=(z['nu']-nu0)/wid;ff=z['total_occupation'];inside=(xx>red)&(xx<blue);xs=np.r_[red,xx[inside],blue];fsrc=np.r_[j['boundary']['red_occ'],ff[inside],j['boundary']['blue_occ']]
 assert np.all(np.diff(xs)>0) and fsrc.min()>0
 fscale=float(fsrc.max());stock_scale=phase*fscale/nh;rows=[];arr={}
 for n in [1,2,4,8]:
  xall=xgrid(s['bounds'],n);xu,inv=np.unique(xall,return_inverse=True);K=np.zeros((len(xall),len(xall)))
  for (i,l),Q in zip(s['pairs'],s['Q'+str(n)]):
   ii=slice(i*(n+1),(i+1)*(n+1));jj=slice(l*(n+1),(l+1)*(n+1));K[ii,jj]+=Q
   if i!=l:K[jj,ii]+=Q.T
  assert K.min()>=0 and rel(K,K.T)<1e-13
  K=(K+K.T)/2;Ku=np.zeros((len(xu),len(xu)));np.add.at(Ku,(inv[:,None],inv[None,:]),K);assert rel(Ku,Ku.T)<1e-13;Ku=(Ku+Ku.T)/2;np.fill_diagonal(Ku,0);assert np.array_equal(Ku,Ku.T)
  mask=(xu>=red)&(xu<=blue);x=np.unique(np.r_[red,xu[mask],blue]);i=np.searchsorted(x,xu[mask]);C=np.zeros((len(x),len(x)));C[np.ix_(i,i)]=Ku[np.ix_(mask,mask)]
  discarded=(Ku[~mask,:].sum()+Ku[mask,:][:,~mask].sum())/Ku.sum();assert discarded>=0
  C/=z0*phase;g=weights(x,nu0,wid);f0=np.exp(np.interp(x,xs,np.log(fsrc)));fine=np.unique(np.r_[x,xs]);fine=np.unique(np.r_[(fine[:-1,None]+np.diff(fine)[:,None]*np.arange(8)/8).ravel(),fine[-1]]);y0=hat_stock(x,fine,(1+wid*fine/nu0)**2*np.exp(np.interp(fine,xs,np.log(fsrc)))/fscale);zr=np.exp(-h*wid*x/(k*T));N=len(x)
  srcx=(z['nu'][z['I']]-nu0)/wid;F=z['Fatom'][z['I']]/stock_scale;ext,P,out=transfer(srcx,x);assert np.array_equal(ext,x) and not out.any();atom=P@F
  sb=j['boundary']['blue_flux']/stock_scale;sr=j['boundary']['red_flux']/stock_scale;kr=sr/y0[0];rate=Hf*(nu0+wid*x[1:])/(wid*np.diff(x));Aatom=float(x@atom)
  def coeff(y):
   f=fscale*y/g;a=y/(g*zr*(1+f));return f,a
  def collision(y):
   f,a=coeff(y);v=1+f;J=C*v[:,None]*v[None,:]*(a[None,:]-a[:,None]);return J.sum(1)
  def paired(y,dy):
   f,a=coeff(y);df=fscale*dy/g;v=1+f;da=dy/(g*zr*v*(v+df))
   b=v[:,None]*v[None,:];db=v[:,None]*df[None,:]+df[:,None]*v[None,:]+df[:,None]*df[None,:]
   daj=da[None,:]-da[:,None];d=C*(b*daj+db*(a[None,:]-a[:,None])+db*daj)
   return d.sum(1)
  def transport(y):
   flow=rate*y[1:];F=np.zeros(N);F[:-1]+=flow;F[1:]-=flow
   R0=kr*y[0];F[0]-=R0;F[-1]+=sb
   return F,R0,float(-np.sum(rate*np.diff(x)*y[1:]))
  tau=.2/max(np.max(C.sum(1)/(g*zr)),np.max(rate),kr) if fixed is None else fixed
  def rhs(t,v):
   y=y0+v[:N];dy=v[N:2*N];yc=y+dy;C0=collision(y);dc=paired(y,dy);tr,rs,work=transport(yc)
   return np.r_[tau*C0,tau*(dc+tr+atom),tau*np.array([atom.sum(),sb,rs,Aatom,blue*sb,red*rs,work,x@dc,x@C0])]
  def direct(t,v,forced):
   y=y0+v;f=collision(y)
   if forced:f=f+transport(y)[0]+atom
   return tau*f
  baseline=np.zeros(2*N+9);atol=np.r_[np.full(N,2e-15),np.full(N,2e-23),np.full(9,2e-23)]
  sols=[]
  for method,rtol in [('DOP853',2e-11),('Radau',2e-10)]:
   a=solve_ivp(rhs,(0.,1.),baseline,method=method,rtol=rtol,atol=atol,t_eval=np.linspace(0,1,17));assert a.success,a.message
   v=a.y.T;st=y0+v[:,:N]+v[:,N:2*N];assert st.min()>0
   delta=v[:,N:2*N];L=v[:,2*N:];nr=delta.sum(1)-L[:,0]-L[:,1]+L[:,2];er=delta@x-L[:,3]-L[:,4]+L[:,5]-L[:,6]-L[:,7]
   gross=np.max(np.sum(abs(L[:,:3]),axis=1));esc=np.max(np.sum(abs(L[:,3:8]),axis=1));nrerr=float(max(abs(nr))/max(gross,1e-300));ererr=float(max(abs(er))/max(esc,1e-300))
   assert max(nrerr,ererr)<1e-10,(nrerr,ererr)
   sols.append(v)
   rows.append(dict(n=n,method=method,nodes=N,tau_s=tau,nfev=a.nfev,discarded_conductance_fraction=float(discarded),min_scaled_stock=float(st.min()),response_L1=float(abs(delta[-1]).sum()),response_photons_per_H=float(abs(delta[-1]).sum()*stock_scale),number_ledger_relative=nrerr,centered_energy_ledger_relative=ererr,net_atom_per_H=float(L[-1,0]*stock_scale),blue_per_H=float(L[-1,1]*stock_scale),red_per_H=float(L[-1,2]*stock_scale),redshift_work_eV_H=float(L[-1,6]*stock_scale*h*wid/e),collision_increment_energy_eV_H=float(L[-1,7]*stock_scale*h*wid/e),baseline_collision_energy_eV_H=float(L[-1,8]*stock_scale*h*wid/e)))
  d0=sols[0][-1,N:2*N];d1=sols[1][-1,N:2*N];solver=rel(d1,d0);assert solver<2e-7,solver
  dsol=[]
  for forced in [False,True]:
   a=solve_ivp(lambda t,v:direct(t,v,forced),(0.,1.),np.zeros(N),method='DOP853',rtol=2e-11,atol=2e-15);assert a.success;dsol.append(a.y[:,-1])
  rows[-1].update(solver_signal_relative=solver,direct_difference_relative=rel(dsol[1]-dsol[0],d0))
  for label,v in [('DOP853',sols[0]),('Radau',sols[1])]:arr[f'{n}_{label}']=v
  arr[f'{n}_x']=x;arr[f'{n}_y0']=y0;arr[f'{n}_source_map']=P;arr[f'{n}_kernel']=C
  print(n,N,'tau',tau,'discard',discarded,'paired agreement',solver,'direct',rows[-1]['direct_difference_relative'],'signal',rows[-1]['response_photons_per_H'],flush=True)
 tag='CONTINUOUS';write(D/(tag+'.json'),dict(rows=rows,owner_sha=sha(R/'OWNERS.json'),owner_arrays_sha=sha(R/'OWNERS.npz'),kernel_sha=sha(D.parent/'r118c4ab_chart_coupling/native_snapshot/INTEGRATED.npz'),stock_scale_photons_H=stock_scale,chart=dict(nu0=nu0,width=wid,red_x=red,blue_x=blue),scope='matched physical snapshot, continuous positive hat initial measure, prescribed atomic/blue flux, responding red outflow; no autonomous exterior/gas replacement'))
 np.savez_compressed(D/(tag+'.npz'),**arr)
if __name__=='__main__':
 import sys
 main(float(sys.argv[1]) if len(sys.argv)>1 else None)
