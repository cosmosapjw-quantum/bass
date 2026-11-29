"""Physical chart overlap remap of a positive piecewise-linear photon measure.
No reconstruction of the native distribution from spikes is claimed."""
from pathlib import Path
import numpy as np,json,hashlib
from numpy.polynomial.legendre import leggauss
from scipy.constants import h,k
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4aa_calibrated_source';Z=D.parent/'r118c4ab_chart_coupling'
R=Path.home()/'Downloads/htt_r109_original_rec/research/r118c4ab_owner_decomposition'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def grid(bounds,n):return np.unique((bounds[:,0,None]+np.diff(bounds,axis=1)*np.arange(n+1)/n).ravel())
def panels(source,target):
 edges=np.unique(np.r_[source,target]);return edges[(edges>=source[0])&(edges<=source[-1])]
def integrate(source,f,edges,n=2):
 # The source density is linear on each source panel; integrate exact clipped intersections.
 t,w=leggauss(n);a,b=edges[:-1],edges[1:];x=(a+b)[:,None]/2+(b-a)[:,None]*t/2
 y=np.interp(x,source,f);mass=(b-a)[:,None]*w*y/2
 return x,mass
def moments(x,m):return np.array([np.sum(m*x**j) for j in range(3)])
def transfer(source,f,target):
 assert np.all(np.diff(source)>0) and np.min(f)>=0
 ee=panels(source,target);x,m=integrate(source,f,ee);q=(ee[:-1]+ee[1:])/2
 good=(q>=target[0])&(q<=target[-1]);idx=np.searchsorted(target,q[good],side='right')-1
 M=np.zeros((len(target)-1,3));v=x[good];w=m[good]
 for j in range(3):np.add.at(M[:,j],idx,np.sum(w*v**j,axis=1))
 spill=m[~good].ravel();sx=x[~good].ravel();before=moments(*integrate(source,f,source));after=M.sum(0)+moments(sx,spill)
 sc=np.array([np.sum(m*np.abs(x)**j) for j in range(3)]);err=np.abs(after-before)/sc
 assert np.max(err)<3e-14 and np.min(M[:,0])>=0 and np.min(m)>=0
 # Fit a linear density per destination interval with matching N,E. Refuse negative endpoints;
 # positive quadrature packets remain authoritative for cells where a linear fit is inadmissible.
 lo=target[:-1];width=np.diff(target);N=M[:,0];u=(M[:,1]-lo*N)/width
 left=(4*N-6*u)/width;right=(6*u-2*N)/width;admit=(left>=0)&(right>=0)
 return dict(M=M,spill=spill,sx=sx,x=x,m=m,err=err,admit=admit,left=left,right=right)
def hat_stock(target,source,f):
 """Integrate density times each destination hat; exact for piecewise linear source."""
 ee=panels(source,target);x,m=integrate(source,f,ee);i=np.searchsorted(target,x,side='right')-1
 assert i.min()>=0 and i.max()<len(target)-1
 u=(x-target[i])/(target[i+1]-target[i]);y=np.zeros(len(target))
 np.add.at(y,i,m*(1-u));np.add.at(y,i+1,m*u)
 return y
def main():
 b=json.loads((Y/'SOURCE_BINDING.json').read_text());prior=json.loads((Z/'REMAP.json').read_text())['rows'];rows=[];arr={}
 for s,t in zip(b['states'][1:-1],b['states'][2:]):
  a=np.load(Y/s['name']/'INTEGRATED.npz');z=np.load(Y/t['name']/'INTEGRATED.npz');nu0=float(a['nu0']);d=float(a['dnu']);d1=float(z['dnu'])
  for n in [1,2,4,8]:
   x=grid(a['bounds'],n);q=x*d1/d;nu=nu0+d*x;f=(nu/nu0)**2/np.expm1(h*nu/(k*s['Tr']))
   r=transfer(x,f,q);out=r['spill'].sum()/r['m'].sum()
   # Independent high-order quadrature of smooth Planck occupation at exact clipped faces.
   gl,gw=leggauss(48)
   def smooth(a,b):
    u=(a+b)/2+(b-a)*gl/2;v=nu0+d*u
    return (b-a)/2*np.dot(gw,(v/nu0)**2/np.expm1(h*v/(k*s['Tr'])))
   ref=(smooth(x[0],q[0])+smooth(q[-1],x[-1]))/smooth(x[0],x[-1])
   old=next((v['spill_number_fraction'] for v in prior if v['source']==s['name'] and v['n']==n),None)
   tag=f"{s['name']}_{t['name']}_{n}";arr[tag+'_M']=r['M'];arr[tag+'_x']=r['x'];arr[tag+'_m']=r['m'];arr[tag+'_q']=q;arr[tag+'_source']=x;arr[tag+'_f']=f
   rows.append(dict(source=s['name'],target=t['name'],n=n,continuous_spill=float(out),smooth_reference=float(ref),spill_relative_error=float(abs(out-ref)/ref),prior_nodal_spill=old,moment_relative=r['err'].tolist(),linear_fit_refused=int(np.count_nonzero(~r['admit'])),positive_subpanels=len(r['x'])))
 # Native physical snapshot: exact C4AB positive log-linear closure, not an independent true spectrum.
 o=json.loads((R/'OWNERS.json').read_text());a=np.load(Z/'native_snapshot/INTEGRATED.npz');v=np.load(R/'OWNERS.npz')
 nu0,d=map(float,[a['nu0'],a['dnu']]);lo,hi=[(o['boundary'][x]-nu0)/d for x in ['red_Hz','blue_Hz']];xx=(v['nu']-nu0)/d;inside=(xx>lo)&(xx<hi);xs=np.r_[lo,xx[inside],hi];fs=np.r_[o['boundary']['red_occ'],v['total_occupation'][inside],o['boundary']['blue_occ']];assert np.min(fs)>0
 def rho(x):return (1+d*x/nu0)**2*np.exp(np.interp(x,xs,np.log(fs)))
 # Reference integrated hats via splitting each target element at every native spike.
 def oracle(x):
  ee=np.unique(np.r_[x,xs]);t,w=leggauss(24);u=(ee[1:]+ee[:-1])[:,None]/2+(ee[1:]-ee[:-1])[:,None]*t/2;m=(ee[1:]-ee[:-1])[:,None]*w*rho(u)/2
  i=np.searchsorted(x,u,side='right')-1;u0=(u-x[i])/(x[i+1]-x[i]);y=np.zeros(len(x));np.add.at(y,i,m*(1-u0));np.add.at(y,i+1,m*u0);return y
 sr=[]
 for n in [1,2,4,8,16]:
  x0=grid(a['bounds'],n);x=np.unique(np.r_[lo,x0[(x0>=lo)&(x0<=hi)],hi]);f=rho(x);nodal=hat_stock(x,x,f);fine=np.unique(np.r_[x,xs]);ref=oracle(x);exact=hat_stock(x,fine,rho(fine))
  # Refined source reconstruction uses 8 subintervals of each native/spectral union.
  xx=np.unique(np.r_[(fine[:-1,None]+np.diff(fine)[:,None]*np.arange(8)/8).ravel(),fine[-1]]);y=hat_stock(x,xx,rho(xx))
  norm=np.sum(abs(ref));row=dict(n=n,nodes=len(x),coarse_l1=float(np.sum(abs(nodal-ref))/norm),union_l1=float(np.sum(abs(exact-ref))/norm),refined_l1=float(np.sum(abs(y-ref))/norm),number_rel=float(abs(y.sum()-ref.sum())/ref.sum()),centered_moment_gross_rel=float(abs(x@(y-ref))/np.sum(abs(x*ref))))
  assert y.min()>0 and row['refined_l1']<row['coarse_l1'];sr.append(row);arr[f'actual_{n}_x']=x;arr[f'actual_{n}_ref']=ref;arr[f'actual_{n}_hat']=y
 out=dict(rows=rows,native_snapshot=sr,source_binding_sha=sha(Y/'SOURCE_BINDING.json'),owner_sha=sha(R/'OWNERS.npz'),kernel_sha=sha(Z/'native_snapshot/INTEGRATED.npz'),scope='continuous positive piecewise-linear density; exact N/E/E2 transfer for represented source; native log-linear occupation closure; no full moving physical evolution')
 (D/'MEASURE.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(D/'MEASURE.npz',**arr);print(json.dumps(out,indent=2))
if __name__=='__main__':main()
