"""Independent continuum Planck moving-chart continuity at actual donor clock."""
from pathlib import Path
import json,hashlib
import numpy as np
from scipy.constants import h,k,c
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4aa_calibrated_source';R=Path.home()/'Downloads/htt_r109_original_rec/research'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 hist=R/'r118c4y_physical_owner/physical_updated.npz';a=np.load(hist);u=a['u'];T=PchipInterpolator(u,3000*a['y'][:,1]);dT=T.derivative()
 b=json.loads((Y/'SOURCE_BINDING.json').read_text());s=b['states'][1];z=np.load(D/'state0/WEAK.npz');nu0=float(z['nu0']);coef=float(z['dnu'])/np.sqrt(float(z['temperature']));nh0=s['nHI']/(1-s['x'])*np.exp(3*u[0]);Tr0=s['Tr']*np.exp(u[0])
 rows=[];gl,gw=leggauss(16)
 def dens(t,x):
  d=coef*np.sqrt(T(t));tr=Tr0*np.exp(-t);nh=nh0*np.exp(-3*t);nu=nu0+d*x;f=1/np.expm1(h*nu/(k*tr));rho=8*np.pi*nu**2*d/c**3/nh*f
  dl=.5*dT(t)/T(t);speed=nu/d+dl*x;z=h*nu/(k*tr);dlnnu=dl*d*x/nu
  du=rho*(3+dl+2*dlnnu-(1+f)*z*(1+dlnnu))
  dx=rho*(1+dl+speed*(2*d/nu-(1+f)*h*d/(k*tr)))
  return rho,speed*rho,du,dx
 for n in [1,2,4,8]:
  x=z[f'x{n}'];faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];v=(faces[:-1]+faces[1:])[:,None]/2+np.diff(faces)[:,None]*gl/2;w=np.diff(faces)[:,None]*gw/2
  # At all donor nodes, the differential identity has near-roundoff residual.
  q=dens(u[:,None,None],v[None,:,:]);den=np.maximum(abs(q[2])+abs(q[3]),1e-300);rel=float(np.max(abs(q[2]-q[3])/den))
  y=np.sum(q[0]*w[None,:,:],axis=2)
  # Independent finite integral of flux difference, using stable analytic face derivative
  # integrated in x and GL16 in u. Also compare direct face flux difference.
  errs=[];face=[];ref=[]
  for l,r in zip(u[:-1],u[1:]):
   t=(l+r)/2+(r-l)*gl[:,None,None]/2;d=dens(t,v[None,:,:]);intdx=(r-l)/2*np.sum((d[3]*w[None,:,:]).sum(2)*gw[:,None],axis=0)
   fl=dens(t,faces[None,:,None])[1][:,:,0];net=(r-l)/2*((fl[:,1:]-fl[:,:-1]).T@gw)
   ref.append(intdx);face.append(net)
  ref=np.array(ref);face=np.array(face);delta=np.diff(y,axis=0);scale=np.sum(abs(ref))
  row=dict(n=n,nodes=len(x),pointwise_relative=rel,integrated_cell_relative=float(np.sum(abs(delta-ref))/scale),direct_face_relative=float(np.sum(abs(face-ref))/scale),max_absolute_cell_error_photons_H=float(np.max(abs(delta-ref))))
  # do not impose tiny relative per cell near zero; normalize by integrated physical reference change.
  assert max(row['integrated_cell_relative'],row['direct_face_relative'])<1e-8 and rel<1e-8
  rows.append(row);print(row,flush=True)
 (D/'REFERENCE_AUDIT.json').write_text(json.dumps(dict(rows=rows,history_sha=sha(hist),scope='continuum collisionless Planck reference solves physical moving chart continuity; GL16 independent cell/face integral, finite reference roundoff not collision error'),indent=2)+'\n')
if __name__=='__main__':main()
