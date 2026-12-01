"""Finite-shear Bianchi I thin-screen *geometric* transfer witness.
No perturbed Einstein-Boltzmann dynamics; scalar statistically isotropic
emission perturbation on a fixed comoving k shell in observer-normalized axes.
"""
import json, hashlib
from pathlib import Path
import numpy as np
from scipy.special import sph_harm_y, spherical_jn
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent
def sphere(n):
    x,w=leggauss(n); ph=np.arange(2*n)*np.pi/n
    mu,az=np.meshgrid(x,ph,indexing='ij')
    mu=mu.ravel();az=az.ravel();s=np.sqrt(1-mu*mu)
    return np.c_[s*np.cos(az),s*np.sin(az),mu],np.repeat(w,2*n)*np.pi/n,np.arccos(mu),az
def run(u,b,H,n,nk,nt,lmax=8):
    e,w,theta,az=sphere(n);khat,wk,_,_=sphere(nk);v,wt=leggauss(nt)
    ut=.5*(u[-1]+u[0])+.5*(u[-1]-u[0])*v; wt*=.5*(u[-1]-u[0])
    beta=CubicSpline(u,b)(ut)-b[-1]
    Ht=CubicSpline(u,H)(ut);a=np.exp(ut-u[-1]);aweight=wt/(a*Ht)
    g=np.exp(np.c_[2*beta,2*beta,-4*beta])
    rnorm=np.sqrt((e*e)@g.T)
    x=e*np.einsum('it,ta,t->ia',1/rnorm,g,aweight)
    be=b[0]-b[-1];ge=np.exp(np.array([2*be,2*be,-4*be]))
    temp=1/np.sqrt((e*e)@ge);temp/=w@temp/(4*np.pi)
    chi=aweight.sum();k=6/chi
    lm=np.array([(l,m) for l in range(lmax+1) for m in range(-l,l+1)])
    Y=np.array([sph_harm_y(l,m,theta,az) for l,m in lm])
    # Scalar screen emission is a fractional temperature fluctuation at emission.
    T=(Y.conj()*(w*temp))@np.exp(1j*k*x@khat.T)
    C=(T*(wk/(4*np.pi)))@T.conj().T
    det=Y.conj()@(w*(temp-1))
    diag=np.diag(C).real;off=C-np.diag(diag)
    off_m=C*(lm[:,1,None]!=lm[None,:,1])
    odd=C*((lm[:,0,None]+lm[None,:,0])%2==1)
    ref=4*np.pi*spherical_jn(lm[:,0],6.)**2
    return dict(C=C,lm=lm,det=det,diag=diag,chi=chi,k=k,redshift_T_range=[float(temp.min()),float(temp.max())],offdiag_relative=float(np.linalg.norm(off)/np.linalg.norm(C)),off_m_relative=float(np.linalg.norm(off_m)/np.linalg.norm(C)),odd_parity_relative=float(np.linalg.norm(odd)/np.linalg.norm(C)),min_eig=float(np.linalg.eigvalsh(C).min()),flrw_diag_relative=float(np.linalg.norm(diag-ref)/np.linalg.norm(ref)))
def main():
    z=np.load(D/'BIANCHI_FV.npz');u=z['run5_u'];b=z['run5_beta'];H=z['run5_mom'][:,2]
    rows={};arrays={}
    for label,bb in [('FLRW_GEOMETRY_CONTROL',np.zeros_like(b)),('BI_FINITE_SHEAR',b)]:
        coarse=run(u,bb,H,18,14,96);fine=run(u,bb,H,24,18,192)
        info={k:v for k,v in fine.items() if k not in ['C','lm','det','diag']}
        info['grid_relative']=float(np.linalg.norm(coarse['C']-fine['C'])/np.linalg.norm(fine['C']))
        info['deterministic_sky_power']=float(np.sum(abs(fine['det'])**2)/(4*np.pi))
        assert info['min_eig']>-1e-12 and info['off_m_relative']<1e-10 and info['odd_parity_relative']<1e-10
        assert info['grid_relative']<1e-7
        if label.startswith('FLRW'):assert info['offdiag_relative']<1e-10 and info['flrw_diag_relative']<1e-10
        else: assert info['offdiag_relative']>1e-3
        rows[label]=info
        for k in ['C','lm','det','diag']:arrays[label+'_'+k]=fine[k]
        print(label,info,flush=True)
    np.savez_compressed(D/'SKY_COVARIANCE.npz',**arrays)
    out=dict(scope='fixed k shell, thin scalar emission, exact collisionless geodesic on actual LRS BI background; zero-beta control retains same expansion (not independent FLRW Einstein solution); no perturbation evolution',quadrature='sky GL24x48, k-direction GL18x36, time GL192; compared 18x36/14x28/96',rows=rows,source_sha=hashlib.sha256((D/'BIANCHI_FV.npz').read_bytes()).hexdigest(),raw_sha=hashlib.sha256((D/'SKY_COVARIANCE.npz').read_bytes()).hexdigest())
    (D/'SKY_COVARIANCE.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
