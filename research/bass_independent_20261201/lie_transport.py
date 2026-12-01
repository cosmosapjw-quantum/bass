"""General Lie-frame kinetic characteristic/phase-volume audit.
Prescribed constant dimensionless S,N,A,R, satisfying Jacobi NA=0.
Not a self-consistent Einstein solution for each representative.
"""
import numpy as np, json, math, sys, time, hashlib
from pathlib import Path
from scipy.integrate import solve_ivp
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;B=D.parents[1]
sys.path.insert(0,str(B))
from bianchi.rays.geodesics import photon_rhs
from bianchi.q.characteristics import Background,rhs_split_ref
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
S=np.array([[-.17,.055,.02],[.055,.065,-.04],[.02,-.04,.105]])
R=np.array([.04,-.025,.075])
# (N diag, A along first basis). h=A^2/(N2*N3), fixed class B.
cases={
'I':([0,0,0],0),'II':([.35,0,0],0),'VI0':([0,.35,-.25],0),'VII0':([0,.35,.25],0),'VIII':([-.3,.35,.25],0),'IX':([.3,.35,.25],0),
'V':([0,0,0],.23),'IV':([0,.35,0],.23),'VIh':([0,.35,-.25],math.sqrt(.4*.35*.25)),'VIIh':([0,.35,.25],math.sqrt(.4*.35*.25)),'III':([0,.35,-.25],math.sqrt(.35*.25)),'VIexceptional':([0,.35,-.25],math.sqrt(.35*.25)/3)}
def grid(n):
 x,w=leggauss(n);p=np.arange(2*n)*np.pi/n;m,p=np.meshgrid(x,p,indexing='ij');r=np.sqrt(1-m*m)
 e=np.stack([r*np.cos(p),r*np.sin(p),m],axis=-1).reshape(-1,3)
 return e,np.repeat(w/(4*n),2*n)
def vel(n,N,A):
 sn=n@S.T;b=np.sum(n*sn,axis=-1);an=n@A
 return -sn+b[:,None]*n+np.cross(R[None,:],n)+np.cross(n@N.T,n)-A+an[:,None]*n,b,an
def evolve(x,N,A,uend,rtol=2e-11):
 m=len(x);y0=np.c_[x,np.zeros((m,2))].ravel()
 def fn(u,y):
  q=y.reshape(m,5);v,b,a=vel(q[:,:3],N,A)
  return np.c_[v,-b,3*b+2*a].ravel()
 sol=solve_ivp(fn,(0,uend),y0,t_eval=[uend],method='DOP853',rtol=rtol,atol=rtol*.02)
 assert sol.success
 y=sol.y[:,-1].reshape(m,5);return y
def basis(n):
 a=np.zeros_like(n);a[np.arange(len(n)),np.argmin(abs(n),axis=1)]=1;a-=np.sum(a*n,axis=1)[:,None]*n;a/=np.linalg.norm(a,axis=1)[:,None];return a,np.cross(n,a)
def mom(e,w,B0):
 v=w*B0;rho=v.sum();q=v@e;pi=np.einsum('a,ai,aj->ij',v,e,e)-rho*np.eye(3)/3
 return rho,q,pi
def run(name,Nd,av):
 N=np.diag(Nd);A=np.array([av,0.,0.]);assert np.linalg.norm(N@A)==0
 e,w=grid(24);I=1+.16*e[:,0]+.1*(3*e[:,2]**2-1);assert I.min()>0
 p=e[::83];v,b,an=vel(p,N,A);bg=Background(h=1.,sigma=S,rot=R,n=N,a=A)
 de=[];dn=[]
 for i,n in enumerate(p):
  de0,dn0=photon_rhs(1.,n,1.,S,N,A,R);dn1,dl=rhs_split_ref(n,0.,0.,bg)
  de.append(abs(de0+1+b[i]));dn.append(max(np.max(abs(dn0-v[i])),np.max(abs(dn1-v[i])),abs(dl+1+b[i])))
 assert max(de)<2e-14 and max(dn)<2e-14
 uend=.6;y=evolve(e,N,A,uend);n=y[:,:3];g=y[:,3];logJ=y[:,4];mass=w*I*np.exp(4*g+logJ)
 rho,q,pi=mom(n,mass,np.ones_like(mass))
 # Geometric Jacobian of actual nonlinear direction map via independent perturbation.
 p=e[::113];a,b=basis(p);eps=3e-6
 def normalize(x):return x/np.linalg.norm(x,axis=1)[:,None]
 center=evolve(p,N,A,uend);z=center[:,:3];da=(evolve(normalize(p+eps*a),N,A,uend)[:,:3]-evolve(normalize(p-eps*a),N,A,uend)[:,:3])/(2*eps);db=(evolve(normalize(p+eps*b),N,A,uend)[:,:3]-evolve(normalize(p-eps*b),N,A,uend)[:,:3])/(2*eps)
 jac=np.linalg.norm(np.cross(da,db),axis=1);jacrel=float(np.max(abs(jac/np.exp(center[:,4])-1)))
 assert jacrel<1e-7
 # independent energy derivative of actual integral and the class-A/B balance
 h=1e-5;f=lambda s:float(w@(I*np.exp(4*s[:,3]+s[:,4])))
 dr=(f(evolve(e,N,A,uend+h))-f(evolve(e,N,A,uend-h)))/(2*h);shear=float(np.sum(S*pi));curv=float(2*A@q);energyerr=abs(dr+shear-curv)/max(abs(dr)+abs(shear)+abs(curv),1e-300)
 assert energyerr<1e-7 and np.max(abs(np.linalg.norm(n,axis=1)-1))<1e-9
 # sphere map is diffeo; integrated area should be 4pi (normalized 1)
 area=float(w@np.exp(logJ));assert abs(area-1)<1e-9
 eig=np.linalg.eigvalsh(pi+rho*np.eye(3)/3);assert np.min(eig)>0
 return dict(name=name,N=Nd,A=av,h=(av*av/(Nd[1]*Nd[2]) if Nd[1]*Nd[2]!=0 else None),max_BASS_ray_rhs_error=max(dn),max_BASS_energy_rhs_error=max(de),jacobian_relative=jacrel,sphere_area=area,rho=rho,flux=q.tolist(),pi=pi.tolist(),energy_derivative=dr,shear_work=shear,classB_divergence=curv,energy_relative=energyerr,omitting_classB_absolute=abs(dr+shear),min_pressure_eig=float(eig.min()))
def main():
 t=time.monotonic();rows=[]
 for name,(N,A) in cases.items():
  x=run(name,N,A);rows.append(x);print(name,'jac',x['jacobian_relative'],'energy',x['energy_relative'],'classB',x['classB_divergence'],flush=True)
 (D/'LIE_RESULT.json').write_text(json.dumps(dict(scope='finite prescribed Lie-frame characteristics, 12 reps including III and exceptional; NOT Einstein solutions for all types',S=S.tolist(),R=R.tolist(),rows=rows,seconds=time.monotonic()-t),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
