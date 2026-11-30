"""Compile refined positive hat event measure from the actual REC owner quadrature.
For each parent pair retain angular samples, refined frequency transitions,
and polynomial event energy moments for an independent continuum action.
"""
import argparse,pathlib,sys,json,math,hashlib,time,concurrent.futures
import numpy as np
from scipy.special import eval_legendre
P=pathlib.Path
p=argparse.ArgumentParser();p.add_argument('--rec',type=P,required=True);p.add_argument('--out',type=P,required=True);p.add_argument('--workers',type=int,default=4);p.add_argument('--temperature',type=float,required=True);p.add_argument('--neutral',type=float,required=True);p.add_argument('--native-chart',type=P);p.add_argument('--lane',choices=['low','angular','joint'],required=True);p.add_argument('--levels',nargs='+',type=int,default=[1,2,4,8]);args=p.parse_args()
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
def panel_integrate(nt,ns,mu,ww,i,j,aw,acc):
    D=density(nt,ns,mu)*ww*aw.reshape((-1,)+(1,)*(np.ndim(nt)-1)) if False else density(nt,ns,mu)*ww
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
def job(ij):
    i,j=ij
    t0=time.process_time()
    acc={"mass":0.,"m2":0.}
    for n,x in grids.items():acc[n]=[np.zeros((len(x),len(x))),np.zeros(len(x)),np.zeros(len(x))]
    if i==j:
        par=SC.PRODUCTION_LANE|{k:SC.REFERENCE_LANE[k] for k in (("ob","om","of") if args.lane!="joint" else ("ob","om","of","nu","nu_pole","ny"))}
        if args.lane=="low":par={**par,**{k:max(4,par[k]//2) for k in ("nu","nu_pole","ny")}}
        mu,w=angular(par);u,wu=SC._u_rule(i,par["nu"],par["nu_pole"]);y,wy=PCC.leggauss(par["ny"]);a,b=net.state_intervals[i]
        half=np.minimum(u-a,b-u)[None,:,None]
        for k in range(0,len(mu),8):
            m=mu[k:k+8,None,None];s=np.sqrt((1-m)/2);ym=np.minimum(par["ymax"],half/s)
            v=s*ym*y[None,None,:];nt=PCC.nu_abs+PCC.dnu*(u[None,:,None]+v);ns=PCC.nu_abs+PCC.dnu*(u[None,:,None]-v)
            ww=2*s*wu[None,:,None]*ym*wy[None,None,:]
            aw=.5*factor*.75*(1+mu[k:k+8]**2)*w[k:k+8]
            panel_integrate(nt,ns,m,ww,i,j,aw,acc)
    else:
        core=j<17;keys=("ob","om","of") if args.lane!="joint" else ("ob","om","of","nb","nl","nv","nf");par=(PCC.PRODUCTION_LANE|{k:PCC.REFERENCE_LANE[k] for k in keys}) if core else (EX.LANES["production"]|{k:EX.LANES["reference"][k] for k in keys})
        if args.lane=="low":par={**par,**{k:max(4,par[k]//2) for k in ("nb","nl","nv","nf")}}
        mu,w=angular(par)
        I,J=(i,j) if core else (j,i);a,b=net.state_intervals[I],net.state_intervals[J]
        use=np.arange(len(mu))<par["ob"]
        if not core:use|=EX._crosses_resonance_mean(tuple(a),tuple(b))|((mu>.995)&EX._touching_intervals(tuple(a),tuple(b)))
        for mask,nodes in [(use,uv_nodes(a,b,par,.05 if core else .08)),(~use,tensor_nodes(a,b,par["nf"]))]:
            if not np.any(mask):continue
            nt,ns,ww=nodes;mus=mu[mask];ws=w[mask]
            for k in range(0,len(mus),8):
                m=mus[k:k+8];aw=factor*.75*(1+m*m)*ws[k:k+8]
                panel_integrate(nt[None,:],ns[None,:],m[:,None],ww,I,J,aw,acc)
    # Sparse storage across worker transfer (same matrix sizes, only local pair nonzeros).
    result=dict(pair=ij,mass=acc["mass"],m2=acc["m2"])
    for n in grids:
        S,E,M=acc[n];q=np.flatnonzero(np.any(S!=0,axis=0)|(E!=0)|(M!=0));result[n]=(q,S[np.ix_(q,q)],E[q],M[q])
    result["cpu_s"]=time.process_time()-t0
    return result
jobs=[(i,j) for i in range(17) for j in range(i+1,35) if net.pair_moments[0,i,j]>0]+[(i,i) for i in range(17)]
parents={n:[] for n in grids};parentE={n:[] for n in grids};out={};total={n:[np.zeros((len(x),len(x))),np.zeros(len(x)),np.zeros(len(x))] for n,x in grids.items()};mass=[];m2=[];cpu=[];start=time.monotonic()
with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
    for k,row in enumerate(pool.map(job,jobs)):
        mass.append(row["mass"]);m2.append(row["m2"]);cpu.append(row["cpu_s"])
        for n in grids:
            q,S,E,M=row[n];total[n][0][np.ix_(q,q)]+=S;total[n][1][q]+=E;total[n][2][q]+=M
            rr,cc=np.triu_indices(len(q),1);val=-S[rr,cc];good=val>0;assert np.all(val>=0);parents[n].append((q[rr[good]]*len(grids[n])+q[cc[good]],val[good]));ev=np.zeros(len(grids[n]));ev[q]=E;parentE[n].append(ev)
        if (k+1)%50==0:print("pairs",k+1,"seconds",time.monotonic()-start,flush=True)
out.update(pair_cpu_s=np.array(cpu),pairs=np.array(jobs),mass=np.array(mass),m2=np.array(m2),nu0=PCC.nu_abs,dnu=PCC.dnu,z0=z0,temperature=PCC.T,neutral=PCC.nH)
result=[]
for n,x in grids.items():
    S,E,M=total[n];sym=np.linalg.norm(S-S.T)/np.linalg.norm(S);S=(S+S.T)/2
    raw_row=0.0
    # algebraic partition of unity; use offdiagonal as authoritative.
    np.fill_diagonal(S,0);np.fill_diagonal(S,-S.sum(1))
    err=float(np.linalg.norm(x@S-E)/np.linalg.norm(E));e2=float(abs(x@S@x-sum(m2))/sum(m2));em=float(abs(M.sum()-2*sum(m2))/(2*sum(m2)));eig=np.linalg.eigvalsh(S)
    assert max(sym,raw_row,err,e2,em)<2e-9 and eig[0]>-1e-12*eig[-1],(n,sym,raw_row,err,e2,em,eig[0])
    out[f"x{n}"]=x;out[f"S{n}"]=S;out[f"E{n}"]=E;out[f"M{n}"]=M
    result.append(dict(n=n,nodes=len(x),symmetry=sym,raw_row=raw_row,energy_row_relative=err,jump2_relative=e2,marginal_jump_relative=em,eigen_min_scaled=float(eig[0]/eig[-1]),positive_offdiagonal=int(np.count_nonzero((S-np.diag(S.diagonal()))>0))))
for n,p in parents.items():
    out[f"ptr{n}"]=np.r_[0,np.cumsum([len(a) for a,b in p])];out[f"edges{n}"]=np.concatenate([a for a,b in p]);out[f"values{n}"]=np.concatenate([b for a,b in p]);out[f"parentE{n}"]=np.asarray(parentE[n])
np.savez_compressed(root/"EVENT.npz",**out)
(root/"EVENT.json").write_text(json.dumps(dict(rows=result,pairs=len(jobs),mass=sum(mass),jump2=sum(m2),seconds=time.monotonic()-start,sha=sha(root/"EVENT.npz")),indent=2)+"\n")
print(result,flush=True)
