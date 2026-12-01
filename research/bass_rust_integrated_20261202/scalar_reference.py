"""Independent original photon hierarchy in vb/vg variables, SciPy BDF."""
import sys, numpy as np,json,hashlib,time
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn
from scipy.constants import physical_constants
D=Path(__file__).resolve().parent;B=Path(sys.argv[1])
sys.path.insert(0,str(B/'research/bass_independent_20261201'))
import classical as C
print('sigma',C.sig,flush=True)
u,dist,vis,tau=np.fromfile(D.parents[1]/'rust/bass_integrated/data/los.bin',dtype='<f8').reshape(-1,4).T
ls=[2,20,100,200,500,1000,1500,2000]
out=[]
for k in [.005,.015,.035,.07,.14,.2]:
 L=32
 a,H,G,Bb,Cc,op=C.bg(u[0]);R=3*Bb/(4*G);v=k*H/(4*G/3+Bb+Cc+2*G*H*32/(45*op));f2=32/45*k*v/op;ps=1-2*G*f2/k**2
 dg=-(k*k+3*H*H*ps)/(G+.75*(Bb+Cc));s=(k*dg/4+H*v)/(op*(1+1/R));vg=v+R*s/(1+R);vb=v-s/(1+R)
 y=np.zeros(5+2*(L+1));y[:5]=[.75*dg,.75*dg,vb,v,1];y[5]=dg;y[6]=4*vg/3;y[7]=f2;y[6+L]=1.25*f2;y[8+L]=.25*f2
 a=solve_ivp(lambda t,y:C.rhs(t,y,k,L),(u[0],u[-1]),y,method='BDF',rtol=2e-10,atol=2e-12,t_eval=u);assert a.success,a.message
 db,dc,vb,vc,ph=a.y[:5];F=a.y[5:6+L];P=a.y[6+L:];vg=.75*F[1]
 G=1.5*C.Hc**2*C.Og/np.exp(u)**2;ps=ph-2*G*F[2]/k**2;Pi=F[2]+P[0]+P[2];hh=np.array([C.bg(t)[1] for t in u]);gp=np.gradient(ph+ps,u,edge_order=2)
 z=[]
 for l in ls:
  x=k*dist;j=spherical_jn(l,x);jp=spherical_jn(l,x,True);jpp=-2*jp/x-(1-l*(l+1)/x**2)*j
  z.append(float(np.trapezoid(vis*((F[0]/4+ps)*j+vb*jp+Pi*(3*jpp+j)/16)/hh+np.exp(-tau)*gp*j,u)))
 name=D/'scalar'/f'ref_k{k}.csv'
 np.savetxt(name,np.c_[u,F[0],db,dc,vb,vg,vc,ph,ps,Pi,vg-vb],delimiter=',',header='u,dg,db,dc,vb,vg,vc,phi,psi,Pi,slip',comments='')
 print(k,a.nfev,z,flush=True);out.append(dict(k=k,nfev=a.nfev,los=z,sha=hashlib.sha256(name.read_bytes()).hexdigest()))
(D/'SCALAR_REFERENCE.json').write_text(json.dumps(out,indent=2)+'\n')
