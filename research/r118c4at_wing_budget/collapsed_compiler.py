"""Compile refined positive hat event measure from the actual REC owner quadrature.
For each parent pair retain angular samples, refined frequency transitions,
and polynomial event energy moments for an independent continuum action.
"""
import argparse,pathlib,sys,json,math,hashlib,time,concurrent.futures
import numpy as np
from scipy.special import eval_legendre
P=pathlib.Path
p=argparse.ArgumentParser();p.add_argument('--rec',type=P,required=True);p.add_argument('--out',type=P,required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--temperature',type=float,required=True);p.add_argument('--neutral',type=float,required=True);p.add_argument('--native-chart',type=P);p.add_argument('--lane',choices=['breakpoint'],required=True);p.add_argument('--pool',type=P,required=True);p.add_argument('--order',type=int,default=7,choices=[7,15]);p.add_argument('--angular-mul',type=int,required=True,choices=[1,2]);p.add_argument('--ymax',type=float,default=9.);p.add_argument('--levels',nargs='+',type=int,default=[1,2,4,8]);p.add_argument('--state',required=True);args=p.parse_args()
rec=args.rec.resolve();root=args.out.resolve();root.mkdir(exist_ok=False,parents=True)
sys.path.insert(0,str(rec/'src'))
from full_bianchi_hyrec.recoil import pair_cell_conductance as PCC, exterior_interface as EX, same_cell_regular as SC
from full_bianchi_hyrec.recoil.nonlinear_bose_runtime import CollisionNetwork
net=CollisionNetwork.from_npz(rec/'data/full_scalar_com_khw_v050.npz')
# Actual source calibration at fixed dimensionless Doppler support.
from scipy.special import kve
PCC.T=args.temperature;PCC.nH=args.neutral
assert PCC.T>0 and PCC.nH>0
PCC.beta=1/(PCC.k*PCC.T);PCC.vD=math.sqrt(2*PCC.k*PCC.T/PCC.M)
PCC.dnu=PCC.nu_int*PCC.vD/PCC.c
PCC.theta=PCC.k*PCC.T/(PCC.M*PCC.c**2);PCC.zeta=1/PCC.theta
PCC.scaledK2=float(kve(2,PCC.zeta))
if not np.isfinite(PCC.scaledK2) or PCC.scaledK2<=0:
    z=PCC.zeta;PCC.scaledK2=math.sqrt(math.pi/(2*z))*(1+15/(8*z)+105/(128*z*z)-945/(3072*z**3))
PCC.const_exact=PCC.nH*PCC.c*PCC.sigT*PCC.area_int*PCC.h*PCC.dnu/(PCC.M*PCC.c**2)
PCC.const_base=PCC.nH*PCC.c*PCC.sigT*PCC.area_abs*PCC.h*PCC.dnu/(PCC.M*PCC.c**2)
assert EX.PCC is PCC and SC.PCC is PCC
factor=8*np.pi*PCC.dnu/PCC.c**3
sha=lambda p:hashlib.sha256(P(p).read_bytes()).hexdigest()
levels=args.levels
assert levels in ([8,16],[2,4,8,16])
def angular(par):
 z,w=PCC.leggauss(par['ob']);c=.5*np.sqrt(.005)*(z+1);cw=.5*np.sqrt(.005)*w
 z,w=PCC.leggauss(par['om']);mu=.5*(.999+.99)*z+.5*(.999-.99);mw=.25*(.999+.99)*w
 z,w=PCC.leggauss(par['of']);t=.5*np.sqrt(.001)*(z+1);tw=.5*np.sqrt(.001)*w
 a=np.r_[-1+2*c*c,mu,1-t*t];b=np.r_[2*c*cw,mw,t*tw];return a,b
def uv_nodes(a,b,par,half):
 at,bt=a;as_,bs=b;lo=(at+as_)/2;hi=(bt+bs)/2;delta=PCC.gamma/PCC.dnu
 breaks=[lo,hi,(at+bs)/2,(bt+as_)/2]
 if lo<0<hi:breaks += [max(lo,-half),0,min(hi,half)]
 breaks=sorted(set(round(float(v),15) for v in breaks if lo-1e-14<=v<=hi+1e-14))
 U=[];W=[]
 for l,r in zip(breaks,breaks[1:]):
  if r-l<1e-14:continue
  if lo<0<hi and abs(l)<=half+1e-14 and abs(r)<=half+1e-14:
   z,w=PCC.leggauss(par['nl']);l1=np.arctan(l/delta);r1=np.arctan(r/delta);t=(l1+r1)/2+(r1-l1)*z/2
   u=delta*np.tan(t);ww=(r1-l1)*w/2*delta/np.cos(t)**2
  else:z,w=PCC.leggauss(par['nb']);u=(l+r)/2+(r-l)*z/2;ww=(r-l)*w/2
  U.extend(u);W.extend(ww)
 u=np.array(U)[:,None];w=np.array(W)[:,None];vmin=np.maximum(at-u,u-bs);vmax=np.minimum(bt-u,u-as_)
 z,wv=PCC.leggauss(par['nv']);v=(vmin+vmax)/2+(vmax-vmin)*z/2
 ww=2*w*(vmax-vmin)/2*wv
 assert np.all(ww>=0)
 return (PCC.nu_abs+PCC.dnu*(u+v)).ravel(),(PCC.nu_abs+PCC.dnu*(u-v)).ravel(),ww.ravel()
def tensor_nodes(a,b,n):
 z,w=PCC.leggauss(n)
 def get(a):return PCC.nu_abs+PCC.dnu*((a[0]+a[1])/2+(a[1]-a[0])*z/2),(a[1]-a[0])*w/2
 nt,wt=get(a);ns,ws=get(b);return np.broadcast_to(nt[:,None],(n,n)).ravel(),np.broadcast_to(ns[None,:],(n,n)).ravel(),(wt[:,None]*ws[None,:]).ravel()
def density(nt,ns,mu):
 # Source owner uses its exact positive conditional squared amplitude.
 v=PCC.const_exact*np.exp(-PCC.beta*PCC.h*ns+PCC.logSmj(ns,nt,mu))*ns*nt*PCC.exact_amp2(ns,nt,mu,amplitude_lane='full')
 if np.any(~np.isfinite(v)) or np.any(v<0):raise ValueError('source integrand not positive finite')
 return v
from numpy.polynomial.legendre import legvander
from numpy.polynomial.legendre import leggauss
# Direct continuum action reference spectra, copied semantically from C2D
# (thermal, smooth dilute/Bose, narrow Bose, steep dilute). One additional
# near-thermal finite-occupation perturbation.

z0=np.exp(-PCC.beta*PCC.h*PCC.nu_abs)
# Global grid identity: identical shared boundaries.
grids={n:np.unique((net.state_intervals[:,0,None]+np.diff(net.state_intervals,axis=1)*np.arange(n+1)/n).ravel()) for n in levels}
if args.native_chart:
    grids[0]=np.load(args.native_chart)["x"]

from breakpoint_nodes import uv_rule,tensor_rule

weights={}
for n,x in grids.items():
 w0=np.load(pathlib.Path(__file__).resolve().parent.parent/'r118c4ao_coarse_dual'/f'WEIGHT_{n}.npz')
 ww=w0['W_hold'] if args.state=='state1329' else w0['W'][int(np.flatnonzero(w0['state_names']==args.state)[0])]
 den=z0*8*np.pi*PCC.nu_abs**2*PCC.dnu/PCC.c**3*PCC.nH
 a=np.zeros((len(x),len(x)));i,j=w0['edge_i'],w0['edge_j'];a[i,j]=a[j,i]=ww/den
 weights[n]=a
def makeacc(i,j):
 out={'mass':0.,'m2':0.,'goal':{n:0. for n in grids},'goalabs':{n:0. for n in grids}}
 for n,x in grids.items():
  ind=np.unique(np.r_[np.flatnonzero((x>=net.state_intervals[i,0])&(x<=net.state_intervals[i,1])),np.flatnonzero((x>=net.state_intervals[j,0])&(x<=net.state_intervals[j,1]))]);loc=np.full(len(x),-1,int);loc[ind]=np.arange(len(ind));out[n]=[ind,loc,np.zeros((len(ind),len(ind))),np.zeros(len(ind))]
 return out
def add(acc,xt,xs,D):
 dx=xt-xs;acc['mass']+=float(D.sum());acc['m2']+=float(D@(dx*dx))
 for n,x in grids.items():
  ind,loc,S,E=acc[n];L=len(ind)
  a=np.clip(np.searchsorted(x,xt,side='right')-1,0,len(x)-2);b=np.clip(np.searchsorted(x,xs,side='right')-1,0,len(x)-2);p=(xt-x[a])/(x[a+1]-x[a]);q=(xs-x[b])/(x[b+1]-x[b])
  assert min(p.min(),q.min())>-1e-9 and max(p.max(),q.max())<1+1e-9
  p=np.clip(p,0,1);q=np.clip(q,0,1)
  for i,j,pr in [(a,b,np.minimum(1-p,1-q)),(a,b+1,np.maximum(q-p,0)),(a+1,b,np.maximum(p-q,0)),(a+1,b+1,np.minimum(p,q))]:
   dd=x[i]-x[j];ok=(dd!=0)&(pr>0)&(D>0);assert np.all(dd[ok]*dx[ok]>=0)
   u,v=loc[i[ok]],loc[j[ok]];assert np.all(u>=0) and np.all(v>=0)
   g=D[ok]*pr[ok]*abs(dx[ok]/dd[ok]);gw=g*weights[n][i[ok],j[ok]];acc['goal'][n]+=math.fsum(gw);acc['goalabs'][n]+=math.fsum(abs(gw));h=np.bincount(u*L+v,weights=g,minlength=L*L).reshape(L,L);S-=h+h.T
   E+=np.bincount(u,weights=g*dd[ok],minlength=L)-np.bincount(v,weights=g*dd[ok],minlength=L)
def sparse(acc):
 out={'mass':acc['mass'],'m2':acc['m2'],'goal':acc['goal'],'goalabs':acc['goalabs']}
 for n in grids:
  ind,loc,S,E=acc[n];N=len(grids[n]);i,j=np.triu_indices(len(S),1);v=-S[i,j];assert min(v)>=0;ok=v>0
  full=np.zeros(N);full[ind]=E;out[n]=(ind[i[ok]]*N+ind[j[ok]],v[ok],full)
  np.fill_diagonal(S,0);np.fill_diagonal(S,-S.sum(1));x=grids[n][ind]
  assert np.linalg.norm(x@S-E)<2e-9*max(np.linalg.norm(E),1e-300)
  assert abs(x@S@x-acc['m2'])<2e-9*max(acc['m2'],1e-300)
 return out
def job(ij):
 i,j=ij
 # The same-cell rule has mu-dependent nodes and cannot use this collapse.
 assert i<j and j>=17
 A,B=makeacc(i,j),makeacc(i,j);t0=time.process_time()
 samples=0;reuse=0;dcpu=0.;projection_nodes=0;groups=[]
 keys=('ob','om','of')
 par=EX.LANES['production']|{k:EX.LANES['reference'][k]*args.angular_mul for k in keys}
 mu,w=angular(par);a,b=net.state_intervals[j],net.state_intervals[i]
 x=grids[16];ak=x[(x>=a[0])&(x<=a[1])];bk=x[(x>=b[0])&(x<=b[1])]
 assert len(ak)==len(bk)==17 and np.array_equal(ak[[0,-1]],a) and np.array_equal(bk[[0,-1]],b)
 use=np.arange(len(mu))<par['ob']
 use|=EX._crosses_resonance_mean(tuple(a),tuple(b))|((mu>.995)&EX._touching_intervals(tuple(a),tuple(b)))
 for mask,nodes in [(use,uv_rule(ak,bk,PCC.gamma/PCC.dnu,.08,args.order,2*args.order+1)),(~use,tensor_rule(ak,bk,args.order))]:
  if not np.any(mask):continue
  xt,xs,wh,wl=nodes;area=(a[1]-a[0])*(b[1]-b[0])
  assert np.all(wh>=0) and np.all(wl>=0)
  assert abs(wh.sum()-area)<1e-8*area and abs(wl.sum()-area)<1e-6*area
  nt=PCC.nu_abs+PCC.dnu*xt;ns=PCC.nu_abs+PCC.dnu*xs;mus=mu[mask];ws=w[mask]
  groups.append([len(mus),len(nt)])
  for p in range(0,len(nt),8192):
   sl=slice(p,p+8192);collapsed=np.zeros(len(nt[sl]))
   for k in range(0,len(mus),16):
    m=mus[k:k+16];aw=factor*.75*(1+m*m)*ws[k:k+16]
    t=time.process_time();f=density(nt[None,sl],ns[None,sl],m[:,None]);dcpu+=time.process_time()-t
    collapsed+=np.sum(f*aw[:,None],axis=0)
    samples+=f.size;reuse+=len(m)*int(np.count_nonzero(wl[sl]))
   assert np.all(collapsed>=0) and np.all(np.isfinite(collapsed))
   xx=(nt[sl]-PCC.nu_abs)/PCC.dnu;yy=(ns[sl]-PCC.nu_abs)/PCC.dnu
   add(A,xx,yy,collapsed*wh[sl]);add(B,xx,yy,collapsed*wl[sl])
   projection_nodes+=2*len(collapsed)
 return ij,sparse(A),sparse(B),samples,reuse,time.process_time()-t0,dcpu,projection_nodes,groups
jobs=[(i,j) for i in range(17) for j in range(i+1,35) if net.pair_moments[0,i,j]>0]+[(i,i) for i in range(17)]
ids=json.loads(args.pool.read_text())['indices'];assert len(ids)==len(set(ids)) and len(ids) in (1,2)
chosen=[jobs[i] for i in ids];start=time.monotonic()
out=dict(indices=np.array(ids),pairs=np.array(chosen),nu0=PCC.nu_abs,dnu=PCC.dnu,z0=z0,temperature=PCC.T,neutral=PCC.nH);rows=[]
with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
 for ix,(ij,a,b,nr,nl,cpu,dcpu,pn,groups) in enumerate(pool.map(job,chosen)):
  assert ij==chosen[ix];rows.append([nr,nl,cpu,dcpu,pn]);print('groups',groups,flush=True)
  for lane,v in [('hi',a),('lo',b)]:
   out[f'{lane}_{ix}_mass']=v['mass'];out[f'{lane}_{ix}_m2']=v['m2']
   for n,(edge,weight,E) in ((n,v[n]) for n in grids):
    out[f'{lane}_{ix}_{n}_goal']=v['goal'][n];out[f'{lane}_{ix}_{n}_goalabs']=v['goalabs'][n];out[f'{lane}_{ix}_{n}_edges']=edge;out[f'{lane}_{ix}_{n}_values']=weight;out[f'{lane}_{ix}_{n}_E']=E
  print('pairs',ix+1,'seconds',time.monotonic()-start,flush=True)
out['work']=np.array(rows);np.savez_compressed(root/'REFERENCE.npz',**out)
(root/'REFERENCE.json').write_text(json.dumps(dict(angular_mul=args.angular_mul,ymax=args.ymax,order=args.order,pairs=len(ids),samples=int(sum(r[0] for r in rows)),shared_low_samples=int(sum(r[1] for r in rows)),worker_cpu=sum(r[2] for r in rows),density_cpu=sum(r[3] for r in rows),projection_nodes=int(sum(r[4] for r in rows)),state=args.state,grouping='mu-independent wing uv/tensor groups only',wall=time.monotonic()-start,sha=sha(root/'REFERENCE.npz')),indent=2)+'\n')
