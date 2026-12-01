"""Exact-in-shear LRS Bianchi I polarized grey kinetic angular finite volumes.
Dimensionless H_i=1, density unit 3 c^2 H_i^2/(8 pi G).
u=ln(a/a_i), sigma=(-s,-s,2s) in H_i units.
Two screen diagonal intensities, axisymmetric parity even, non-tilted electrons.
No line, spectral or stochastic perturbations. Uniform mu cells, exact cell moments.
"""
import math,time,json,hashlib,sys
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import eval_legendre
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent; B=D.parents[1]
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
class Mesh:
    def __init__(self,n):
        self.n=n;self.edge=np.linspace(-1.,1.,n+1);self.d=2/n;self.mu=(self.edge[:-1]+self.edge[1:])/2
        self.mu2=self.mu**2+self.d**2/12;self.w=np.ones(n)/n
        # axisymmetric screen coherency Mxx=Myy and Mzz. Cell-averaged gain.
        m=self.mu2;self.U=1.5*np.block([[m[:,None],(1-m)[:,None]],[np.ones((n,1)),np.zeros((n,1))]])
        self.V=np.block([[.5*self.w*m,.5*self.w],[self.w*(1-m),np.zeros(n)]])
        self.K=self.U@self.V
        self.L=self.K-np.eye(2*n)
        assert np.max(abs(self.K.sum(0)-1))<1e-13
        assert np.max(abs(self.K.sum(1)-1))<1e-13
        assert np.max(abs(self.K-self.K.T))<1e-14
        assert np.min(self.K)>=0
        self.quad=3*m-1
    def coll(self,j):return self.U@(self.V@j)-j
    def moment(self,j):
        I=j[:self.n]+j[self.n:]
        rho=self.w@I;pz=self.w@(self.mu2*I)
        return rho,pz-rho/3
    def transport(self,j,q,order=1):
        # conservation form from d ln(a^4 I)/du=-4 Sigma_nn
        y=j.reshape(2,self.n);f=np.zeros((2,self.n+1));v=-3*q*self.edge*(1-self.edge**2)
        if order==1:
            f[:,1:-1]=v[1:-1]*np.where(v[None,1:-1]>=0,y[:,:-1],y[:,1:])
        else:
            # monotonized central slopes; initial/current states positive.
            d0=y[:,1:-1]-y[:,:-2];d1=y[:,2:]-y[:,1:-1];sg=np.sign(d0)
            s=np.zeros_like(y);s[:,1:-1]=np.where(d0*d1>0,sg*np.minimum(np.minimum(2*abs(d0),2*abs(d1)),abs(d0+d1)/2),0)
            f[:,1:-1]=v[1:-1]*np.where(v[None,1:-1]>=0,y[:,:-1]+.5*s[:,:-1],y[:,1:]-.5*s[:,1:])
        return (-np.diff(f,axis=1)/self.d-q*self.quad[None,:]*y).ravel()
    def exact_cells(self,b):
        x,w=leggauss(16);mu=self.mu[:,None]+self.d*x[None,:]/2
        b4=(np.exp(-2*b)*(1-mu**2)+np.exp(4*b)*mu**2)**-2
        I=b4@(w/2);return np.r_[I/2,I/2]
    def cl(self,j,lmax=12):
        I=j[:self.n]+j[self.n:];# bolometric effective T only, not spectral Planck
        T=I**.25;T=T/(self.w@T)-1
        x,w=leggauss(12);p=self.mu[:,None]+self.d*x[None,:]/2
        return np.array([4*np.pi*(self.w@(T*(eval_legendre(l,p)@(w/2))))**2 for l in range(lmax+1)])
def qss(m):
    j=np.ones(2*m.n)/2
    # Shear-induced source with transport evaluated about the exact isotropic field.
    src=m.transport(j,1.)
    src-=np.mean(src)
    h=np.linalg.solve(-m.L+np.ones_like(m.L)/(2*m.n),src)
    assert np.max(abs(m.L@h+src))<1e-12
    return m.moment(h)[1],float(np.min(j+1e-3*h))
def run(n,depth,order,expansion,eps=.18,rtol=1e-8):
    mesh=Mesh(n);rho_m0=.48;rho_r0=1-rho_m0-eps**2;u=np.linspace(0,1.3,131)
    j0=np.ones(2*n)/2*rho_r0;y0=np.r_[0.,eps,1.,j0]
    def collision(u):return depth*np.exp(-2*u)
    def fun(u,y):
        beta,s,Hvar=y[:3];j=y[3:];m=rho_m0*np.exp(-3*u);rad,pi=mesh.moment(j);a4=np.exp(-4*u);r=rad*a4;p=pi*a4
        Hg=np.sqrt(m+r+s*s);H=Hg if expansion=='gauss' else Hvar
        q=s/H;dH=-(1.5*m+2*r+3*s*s)/H
        return np.r_[q,-3*s+1.5*p/H,dH,mesh.transport(j,q,order)+collision(u)/H*mesh.coll(j)]
    z=solve_ivp(fun,(u[0],u[-1]),y0,method='BDF',rtol=rtol,atol=rtol*1e-2,t_eval=u)
    assert z.success,z.message
    j=z.y[3:].T;bs,ss,HH=z.y[:3];g=[];led=[];mom=[];ex=[]
    for i,t in enumerate(u):
        rho,pi=mesh.moment(j[i]);a4=np.exp(-4*t);m=rho_m0*np.exp(-3*t);Hg=np.sqrt(m+a4*rho+ss[i]**2)
        q=ss[i]/(Hg if expansion=='gauss' else HH[i]);d=fun(t,z.y[:,i]);dr=mesh.moment(d[3:])[0]
        # exact discrete energy identity d(a^4 rho)/du=-sigma:pi/H=-3 q*pi_zz
        led.append(abs(dr+3*q*pi));g.append(abs(HH[i]**2-Hg**2)/Hg**2);mom.append([rho,pi,Hg])
        if depth==0:
            exact=mesh.exact_cells(bs[i])*rho_r0
            ex.append(float(np.linalg.norm(j[i]-exact)/np.linalg.norm(exact)))
    cl=mesh.cl(j[-1]);rho,pi,Hg=mom[-1];q=qss(mesh)
    out=dict(n=n,depth=depth,order=order,expansion=expansion,initial_s=eps,rtol=rtol,nfev=z.nfev,final_beta=float(bs[-1]),final_s=float(ss[-1]),final_rho_comoving=rho,final_pi_over_rho=pi/rho,final_H=Hg,max_gauss_drift=max(g),max_discrete_energy_res=max(led),min_screen=float(j.min()),exact_collisionless_max_L2=max(ex) if ex else None,Cl=cl.tolist(),qss_pi_per_Sigma=q[0])
    assert out['max_discrete_energy_res']<1e-12 and out['min_screen']>0 and out['max_gauss_drift']<1e-4
    print('Bianchi',n,depth,order,expansion,'beta',out['final_beta'],'pi/rho',out['final_pi_over_rho'],'error',out['exact_collisionless_max_L2'],'gauss',max(g),flush=True)
    return out,dict(u=u,beta=bs,s=ss,H=HH,J=j,mom=np.array(mom),Cl=cl)

def exact_collision_check():
    # compare BASS existing rank-nine continuum exponential against independent dense
    # axisymmetric fixed-grid operator on Gaussian quadrature (no cell averaging).
    import importlib.util
    sp=importlib.util.spec_from_file_location('bass_pol',B/'bianchi/q/polarization.py');p=importlib.util.module_from_spec(sp);sp.loader.exec_module(p)
    mu,w=leggauss(12);ph=np.linspace(0,2*np.pi,24,endpoint=False);m,ph=np.meshgrid(mu,ph,indexing='ij');m=m.ravel();ph=ph.ravel();r=np.sqrt(1-m*m)
    e=np.c_[r*np.cos(ph),r*np.sin(ph),m];et=np.c_[m*np.cos(ph),m*np.sin(ph),-r];ep=np.c_[-np.sin(ph),np.cos(ph),np.zeros_like(ph)];ww=np.repeat(w,24)*2*np.pi/24
    j0=(.5+.15*eval_legendre(2,m)+.04*eval_legendre(4,m));j1=.5-.05*eval_legendre(2,m)
    J=j0[:,None,None]*et[:,:,None]*et[:,None,:]+j1[:,None,None]*ep[:,:,None]*ep[:,None,:]
    W=w/2;x=mu**2;n=len(mu);U=1.5*np.block([[x[:,None],(1-x)[:,None]],[np.ones((n,1)),np.zeros((n,1))]]);V=np.block([[.5*W*x,.5*W],[W*(1-x),np.zeros(n)]])
    from scipy.linalg import expm
    a=np.r_[j0[::24],j1[::24]];out=[]
    for dt in [.01,1.,10.,1000.]:
        dense=expm(dt*(U@V-np.eye(2*n)))@a;JJ=p.collide(e,ww,J,dt);v=np.r_[np.einsum('ai,aij,aj->a',et,JJ,et)[::24],np.einsum('ai,aij,aj->a',ep,JJ,ep)[::24]]
        err=float(np.max(abs(dense-v)));assert err<1e-11 and p.screen_leak(e,JJ)<1e-12;out.append(dict(depth=dt,dense_max_abs=err,min_screen=float(min(v)),eigenvalues=p.kcal_eigenvalues_numeric(e,ww)))
    return out

def actual_track():
    # Actual finite-shear BASS tracks: compare its deformation F and direct null map
    # using fixed covariant momenta (type I, zero curvature). F is the archived map.
    path=B/'research/r118c3e_geometry_tracks/plusfine.csv';a=np.genfromtxt(path,names=True,delimiter=',');u=np.log(a['a']);F=np.stack([a[f'F{i}{j}'] for i in range(3) for j in range(3)],axis=1).reshape(-1,3,3)
    # No assumption about F convention: report det and singular values, then use
    # known stored F as a momentum deformation only after independent ODE comparison.
    from scipy.interpolate import CubicSpline
    S=np.zeros((len(a),3,3));v=np.array([a[f'S{i}'] for i in range(5)]).T
    S[:,0,0]=v[:,0]/np.sqrt(2)-v[:,1]/np.sqrt(6);S[:,1,1]=-v[:,0]/np.sqrt(2)-v[:,1]/np.sqrt(6);S[:,2,2]=2*v[:,1]/np.sqrt(6)
    S[:,0,1]=S[:,1,0]=v[:,2]/np.sqrt(2);S[:,0,2]=S[:,2,0]=v[:,3]/np.sqrt(2);S[:,1,2]=S[:,2,1]=v[:,4]/np.sqrt(2)
    sp=CubicSpline(u,S,axis=0)
    d=solve_ivp(lambda t,y:(-sp(t)@y.reshape(3,3)).ravel(),(u[0],u[-1]),np.eye(3).ravel(),rtol=1e-11,atol=1e-13,method='DOP853',t_eval=u[::128])
    assert d.success
    Dm=d.y.T.reshape(-1,3,3);Ft=F[::128];diffs={str(k):float(np.max(abs(Dm-vv))) for k,vv in [('direct',Ft),('inverse',np.linalg.inv(Ft)),('transpose',Ft.transpose(0,2,1)),('inverse_transpose',np.linalg.inv(Ft).transpose(0,2,1))]}
    return dict(source_sha=sha(path),u_range=u[[0,-1]].tolist(),max_det_deviation=float(np.max(abs(np.linalg.det(Dm)-1))),map_convention_comparison=diffs,scope='archived plusfine shear path vs integrated -Sigma momentum matrix; may differ if stored frame convention differs; no exact match assumed')
def main():
    t=time.monotonic();rows=[];raw={}
    for depth,order,exp,n,rtol,eps in [(0,1,'gauss',32,1e-9,.18),(0,1,'gauss',64,1e-9,.18),(0,1,'gauss',128,1e-9,.18),(0,2,'gauss',64,1e-8,.18),(0,2,'gauss',128,1e-8,.18),(0,2,'gauss',256,1e-8,.18),(30,2,'gauss',64,1e-8,.18),(30,2,'gauss',128,1e-8,.18),(30,2,'gauss',128,2e-9,.18),(30,2,'raychaudhuri',128,1e-8,.18),(300,2,'gauss',64,1e-8,.18),(30,1,'gauss',32,1e-9,0.)]:
        o,z=run(n,depth,order,exp,eps,rtol);key=f'run{len(rows)}';raw.update({key+'_'+k:v for k,v in z.items()});o['key']=key;rows.append(o)
    track=actual_track();pol=exact_collision_check()
    np.savez_compressed(D/'BIANCHI_FV.npz',**raw);out=dict(scope='nonperturbative LRS BI polarized grey kinetic finite volume, Gauss and independent H, Thomson at rest, synthetic dimensionless opacity. Existing BASS polarized collision and actual geometry checked separately.',rows=rows,pol_collision=pol,actual_track=track,raw_sha=sha(D/'BIANCHI_FV.npz'),seconds=time.monotonic()-t)
    (D/'C2_RESULT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('C2 DONE',track,pol,flush=True)
if __name__=='__main__':main()
