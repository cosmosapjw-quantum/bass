"""Compile refined positive hat event measure from the actual REC owner quadrature.
For each parent pair retain angular samples, refined frequency transitions,
and polynomial event energy moments for an independent continuum action.
"""
import argparse,pathlib,sys,json,math,hashlib,time,concurrent.futures
import numpy as np
from scipy.special import eval_legendre
P=pathlib.Path
p=argparse.ArgumentParser();p.add_argument('--rec',type=P,required=True);p.add_argument('--out',type=P,required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--temperature',type=float,required=True);p.add_argument('--neutral',type=float,required=True);p.add_argument('--native-chart',type=P);p.add_argument('--lane',choices=['nested'],required=True);p.add_argument('--pool',type=P,required=True);p.add_argument('--levels',nargs='+',type=int,default=[1,2,4,8]);args=p.parse_args()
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
def panel_integrate(nt,ns,mu,ww,i,j,aw,acc,precomputed):
    D=precomputed*ww
    shape=D.shape
    D=(D*aw.reshape((len(aw),)+(1,)*(len(shape)-1))).ravel()
    xt=np.broadcast_to((nt-PCC.nu_abs)/PCC.dnu,shape).ravel()
    xs=np.broadcast_to((ns-PCC.nu_abs)/PCC.dnu,shape).ravel()
    dx=xt-xs;acc["mass"]+=float(D.sum());acc["m2"]+=float(np.dot(D,dx*dx))
    for n,x in grids.items():
        a=np.minimum(len(x)-2,np.maximum(0,np.searchsorted(x,xt,side="right")-1));b=np.minimum(len(x)-2,np.maximum(0,np.searchsorted(x,xs,side="right")-1))
        p=(xt-x[a])/(x[a+1]-x[a]);q=(xs-x[b])/(x[b+1]-x[b])
        assert min(p.min(),q.min())>-1e-10 and max(p.max(),q.max())<1+1e-10
        # Quantile coupling of two ordered hat distributions. When xt>=xs,
        # all nonzero joint weights have X_t>=X_s (and conversely).
        L=len(x);S,E,M=acc[n]
        for it,is_,prob in [(a,b,np.minimum(1-p,1-q)),(a,b+1,np.maximum(q-p,0)),(a+1,b,np.maximum(p-q,0)),(a+1,b+1,np.minimum(p,q))]:
            delta=x[it]-x[is_];mask=(delta!=0)&(prob>0);assert np.all(delta[mask]*dx[mask]>=0)
            g=D[mask]*prob[mask]*abs(dx[mask]/delta[mask])
            u=it[mask];v=is_[mask];h=np.bincount(u*L+v,weights=g,minlength=L*L).reshape(L,L)
            S-=h+h.T
            E+=np.bincount(u,weights=g*delta[mask],minlength=L)-np.bincount(v,weights=g*delta[mask],minlength=L)
        for idx,w in [(a,1-p),(a+1,p),(b,1-q),(b+1,q)]:
            M+=np.bincount(idx,weights=D*dx*dx*w,minlength=L)

from nested_rule import rule
def uv_rule(a,b,par,half):
 at,bt=a;as_,bs=b;lo=(at+as_)/2;hi=(bt+bs)/2;delta=PCC.gamma/PCC.dnu
 br=[lo,hi,(at+bs)/2,(bt+as_)/2]
 if lo<0<hi:br += [max(lo,-half),0,min(hi,half)]
 br=sorted(set(round(float(v),15) for v in br if lo-1e-14<=v<=hi+1e-14))
 U=[];W=[];L=[]
 for l,r in zip(br,br[1:]):
  if r-l<1e-14:continue
  if lo<0<hi and abs(l)<=half+1e-14 and abs(r)<=half+1e-14:
   z,w,g=rule(par['nl']);a0=np.arctan(l/delta);b0=np.arctan(r/delta);t=(a0+b0)/2+(b0-a0)*z/2;u=delta*np.tan(t);jac=(b0-a0)/2*delta/np.cos(t)**2
  else:
   z,w,g=rule(par['nb']);u=(l+r)/2+(r-l)*z/2;jac=(r-l)/2
  U.extend(u);W.extend(w*jac);L.extend(g*jac)
 u=np.array(U)[:,None];w=np.array(W)[:,None];l=np.array(L)[:,None]
 vmin=np.maximum(at-u,u-bs);vmax=np.minimum(bt-u,u-as_);z,wv,lv=rule(par['nv']);v=(vmin+vmax)/2+(vmax-vmin)*z/2
 jac=vmax-vmin;return (PCC.nu_abs+PCC.dnu*(u+v)).ravel(),(PCC.nu_abs+PCC.dnu*(u-v)).ravel(),(jac*w*wv).ravel(),(jac*l*lv).ravel()
def tensor_rule(a,b,n):
 z,w,l=rule(n)
 def f(a):return PCC.nu_abs+PCC.dnu*((a[0]+a[1])/2+(a[1]-a[0])*z/2),(a[1]-a[0])*w/2,(a[1]-a[0])*l/2
 nt,wt,lt=f(a);ns,ws,ls=f(b)
 return np.broadcast_to(nt[:,None],(n,n)).ravel(),np.broadcast_to(ns[None,:],(n,n)).ravel(),(wt[:,None]*ws[None,:]).ravel(),(lt[:,None]*ls[None,:]).ravel()
def same_rule(i):
 a,b=net.state_intervals[i];pole=PCC.gamma/PCC.dnu;half=min(.08,.45*(b-a));br=[a,b]
 if a<0<b:br += [max(a,-half),0,min(b,half)]
 br=sorted(set(round(float(v),15) for v in br));U=[];W=[];L=[]
 for l,r in zip(br,br[1:]):
  if r-l<1e-14:continue
  if a<0<b and abs(l)<=half+1e-14 and abs(r)<=half+1e-14:
   z,w,g=rule(127);a0=np.arctan(l/pole);b0=np.arctan(r/pole);t=(a0+b0)/2+(b0-a0)*z/2;u=pole*np.tan(t);jac=(b0-a0)/2*pole/np.cos(t)**2
  else:z,w,g=rule(31);u=(l+r)/2+(r-l)*z/2;jac=(r-l)/2
  U.extend(u);W.extend(w*jac);L.extend(g*jac)
 return np.array(U),np.array(W),np.array(L)
def newacc():
 a={'mass':0.,'m2':0.}
 for n,x in grids.items():a[n]=[np.zeros((len(x),len(x))),np.zeros(len(x)),np.zeros(len(x))]
 return a
def sparse(acc):
 out={'mass':acc['mass'],'m2':acc['m2']}
 for n in grids:
  S,E,M=acc[n];N=len(S);i,j=np.triu_indices(N,1);v=-S[i,j];assert min(v)>=0
  ok=v>0;out[n]=(i[ok]*N+j[ok],v[ok],E)
  np.fill_diagonal(S,0);np.fill_diagonal(S,-S.sum(1));x=grids[n]
  assert np.linalg.norm(x@S-E)<=2e-9*max(np.linalg.norm(E),1e-300)
  assert abs(x@S@x-acc['m2'])<=2e-9*max(acc['m2'],1e-300)
 return out
def job(ij):
 i,j=ij;A,B=newacc(),newacc();t0=time.process_time();samples=0;reuse=0;density_cpu=0.
 def call(nt,ns,m,wh,wl,aw,I,J):
  nonlocal samples,reuse,density_cpu
  t=time.process_time();f=density(nt,ns,m);density_cpu+=time.process_time()-t
  shape=np.broadcast_shapes(f.shape,wh.shape);samples+=int(np.prod(shape));reuse+=int(np.count_nonzero(np.broadcast_to(wl,shape)))
  panel_integrate(nt,ns,m,wh,I,J,aw,A,f);panel_integrate(nt,ns,m,wl,I,J,aw,B,f)
 if i==j:
  par=SC.PRODUCTION_LANE|{k:SC.REFERENCE_LANE[k] for k in ('ob','om','of')};mu,w=angular(par);u,wu,lu=same_rule(i);y,wy,ly=rule(31);a,b=net.state_intervals[i];half=np.minimum(u-a,b-u)[None,:,None]
  for k in range(0,len(mu),8):
   m=mu[k:k+8,None,None];s0=np.sqrt((1-m)/2);ym=np.minimum(par['ymax'],half/s0);v=s0*ym*y[None,None,:];nt=PCC.nu_abs+PCC.dnu*(u[None,:,None]+v);ns=PCC.nu_abs+PCC.dnu*(u[None,:,None]-v)
   wh=2*s0*wu[None,:,None]*ym*wy[None,None,:];wl=2*s0*lu[None,:,None]*ym*ly[None,None,:];aw=.5*factor*.75*(1+mu[k:k+8]**2)*w[k:k+8]
   call(nt,ns,m,wh,wl,aw,i,j)
 else:
  core=j<17;keys=('ob','om','of');par=(PCC.PRODUCTION_LANE|{k:PCC.REFERENCE_LANE[k] for k in keys}) if core else (EX.LANES['production']|{k:EX.LANES['reference'][k] for k in keys})
  par.update(nb=31,nl=127,nv=31,nf=31);mu,w=angular(par);I,J=(i,j) if core else (j,i);a,b=net.state_intervals[I],net.state_intervals[J];use=np.arange(len(mu))<par['ob']
  if not core:use|=EX._crosses_resonance_mean(tuple(a),tuple(b))|((mu>.995)&EX._touching_intervals(tuple(a),tuple(b)))
  for mask,nodes in [(use,uv_rule(a,b,par,.05 if core else .08)),(~use,tensor_rule(a,b,par['nf']))]:
   if not np.any(mask):continue
   nt,ns,wh,wl=nodes;mus=mu[mask];ws=w[mask]
   for k in range(0,len(mus),8):
    m=mus[k:k+8];aw=factor*.75*(1+m*m)*ws[k:k+8];call(nt[None,:],ns[None,:],m[:,None],wh,wl,aw,I,J)
 return (ij,sparse(A),sparse(B),samples,reuse,time.process_time()-t0,density_cpu)
jobs=[(i,j) for i in range(17) for j in range(i+1,35) if net.pair_moments[0,i,j]>0]+[(i,i) for i in range(17)]
ids=json.loads(args.pool.read_text())['indices'];assert len(ids)==len(set(ids))==64
chosen=[jobs[i] for i in ids];start=time.monotonic()
out=dict(indices=np.array(ids),pairs=np.array(chosen),nu0=PCC.nu_abs,dnu=PCC.dnu,z0=z0,temperature=PCC.T,neutral=PCC.nH);rows=[]
with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
 for ix,(ij,a,b,nr,nl,cpu,dcpu) in enumerate(pool.map(job,chosen)):
  assert ij==chosen[ix]
  rows.append([nr,nl,cpu,dcpu])
  for lane,v in [('hi',a),('lo',b)]:
   out[f'{lane}_{ix}_mass']=v['mass'];out[f'{lane}_{ix}_m2']=v['m2']
   for n,(edge,weight,E) in ((n,v[n]) for n in grids):
    out[f'{lane}_{ix}_{n}_edges']=edge;out[f'{lane}_{ix}_{n}_values']=weight;out[f'{lane}_{ix}_{n}_E']=E
  if (ix+1)%8==0:print('pairs',ix+1,'seconds',time.monotonic()-start,flush=True)
out['work']=np.array(rows);np.savez_compressed(root/'NESTED.npz',**out)
(root/'NESTED.json').write_text(json.dumps(dict(pairs=len(ids),samples=int(sum(r[0] for r in rows)),shared_low_samples=int(sum(r[1] for r in rows)),worker_cpu=sum(r[2] for r in rows),density_cpu=sum(r[3] for r in rows),wall=time.monotonic()-start,sha=sha(root/'NESTED.npz')),indent=2)+'\n')
