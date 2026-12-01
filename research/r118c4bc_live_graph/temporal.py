"""Source-driven well-balanced scalar COM on exact C4Y owner clock.
Responsive lumped atomic absorption, retained line centre, prescribed actual upstream boundary.
Positive event graph; one LU factorization reused for residual corrections.
"""
from pathlib import Path
import numpy as np,json,hashlib,math,time,sys,importlib.util
from scipy.constants import h,k,c,e
from scipy.interpolate import PchipInterpolator
from scipy.linalg import solve,solve_banded,lu_factor,lu_solve
import argparse
from precision_math import edge_action,projected_residual,ld
from scipy.sparse import csc_matrix
from scipy.sparse.linalg import splu
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;W=D.parent/'r118c4ae_weak_recoil';Y=D.parent/'r118c4aa_calibrated_source';R=Path.home()/'Downloads/htt_r109_original_rec/research'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def hats(x,q):
 j=np.minimum(len(x)-2,np.searchsorted(x,q,side='right')-1);assert j.min()>=0 and q.max()<=x[-1]
 f=(q-x[j])/(x[j+1]-x[j]);P=np.zeros((len(x),len(q)));P[j,np.arange(len(q))]=1-f;P[j+1,np.arange(len(q))]=f
 assert P.min()>=0 and np.max(abs(P.sum(0)-1))<1e-15 and np.max(abs(x@P-q))<1e-12
 return P
G=D.parent/'r118c4ag_nonlocal_closure';Y0=D.parent/'r118c4ah_temporal_sparse'
def main():
 parser=argparse.ArgumentParser();parser.add_argument('--lane',choices=['rebase'],required=True);parser.add_argument('--n',type=int,choices=[4,8,16],required=True);parser.add_argument('--substeps',type=int,choices=[1,2,4],required=True);parser.add_argument('--epsilon',type=float,default=None);parser.add_argument('--out',type=Path,required=True);parser.add_argument('--solver',choices=['dense','sparse','rank_one'],default='dense');parser.add_argument('--graph-dir',type=Path,default=D/'rebase');args=parser.parse_args();assert args.solver=='rank_one' and args.epsilon is None;args.out.mkdir(parents=True,exist_ok=True)
 hist=R/'r118c4y_physical_owner/physical_updated.npz';geo=R/'r118c4y_physical_owner/PHYSICAL2.npz';a=np.load(hist);g=np.load(geo);u=a['u'];s=np.load(D.parent/'r118c4af_positive_source/SOURCE.npz');src=load(D.parent/'r118c4af_positive_source/SOURCE.json')
 assert np.array_equal(u,g['u']) and np.array_equal(u,s['u']) and src['history_sha']==sha(hist) and src['geometry_sha']==sha(geo)
 bind=load(Y/'SOURCE_BINDING.json');states=sorted(bind['states'][1:],key=lambda r:r['T']);zs=[np.load(W/v['name']/'WEAK.npz') for v in states];qs=[np.load(Y/v['name']/'INTEGRATED.npz') for v in states];Ts=np.array([v['T'] for v in states]);pgraph=np.load(args.graph_dir/'LIFTED.npz');zs=[np.load(args.graph_dir/v['name']/'EVENT.npz') for v in states]
 if args.epsilon is not None:
  sparse=np.load(Y0/'SPARSE.npz');pgraph={tag+'_L':sparse[tag+f'_e{args.epsilon:g}'] for tag in [f"{v['name']}_{args.n}" for v in states]}
 nu0=float(zs[0]['nu0']);coef=float(zs[0]['dnu'])/np.sqrt(Ts[0]);X=PchipInterpolator(u,a['y'][:,0]);Tm=PchipInterpolator(u,3000*a['y'][:,1]);dTm=Tm.derivative();H=PchipInterpolator(u,np.log(g['base_h']*2.1842852410855023e-18));v0=next(v for v in states if v['index']==0)
 nH0=v0['nHI']/(1-v0['x'])*np.exp(3*u[0]);Tr0=v0['Tr']*np.exp(u[0]);scale=8*np.pi*nu0**2*coef*np.sqrt(Tm(u[0]))/c**3/(nH0*np.exp(-3*u[0]))*1e-17
 rows=[];arrays={'event':{}};gl,gw=leggauss(12)
 for n in [args.n]:
  x=zs[0][f'x{n}'];N=len(x);faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
  K={k:[] for k in arrays};Es=[]
  for state,z,q in zip(states,zs,qs):
   den=float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral']);S=-z[f'S{n}']/den;C=-pgraph[f"{state['name']}_{n}_L"]/den
   for m in [S,C]:np.fill_diagonal(m,0)
   K['event'].append(C);Es.append(z[f'E{n}']/den)
  def fields(t,kind):
   T=float(Tm(t));d=coef*np.sqrt(T);nh=nH0*np.exp(-3*t);tr=Tr0*np.exp(-t);phase=8*np.pi*nu0**2*d/c**3/nh/scale;Hf=np.exp(H(t));j=min(len(Ts)-2,max(0,int(np.searchsorted(Ts,T)-1)));f=(T-Ts[j])/(Ts[j+1]-Ts[j]);assert -1e-12<=f<=1+1e-12
   C=((1-f)*K[kind][j]+f*K[kind][j+1])*(nh*(1-X(t))/Hf);E=((1-f)*Es[j]+f*Es[j+1])*(nh*(1-X(t))/Hf)
   m=w*(1+d*v/nu0)**2;zr=np.exp(-h*d*v/(k*T));gg=m.sum(1);pi=(m*zr).sum(1)
   f0=np.exp(-h*(nu0+d*v)/(k*tr));z=np.expm1(h*d*v/k*(1/T-1/tr));a0=phase*np.exp(-h*nu0/(k*tr));ar=(m*zr*(z+f0)/(1-f0)).sum(1)/pi
   pref=a0*pi*(1+ar);speed=nu0/d+faces*(1+.5*float(dTm(t))/T);rate=speed[:-1]*(1+d*faces[:-1]/nu0)**2/gg
   return C,E,pi,gg,pref,a0*ar,rate,d,phase,speed[-1]*(1+d*faces[-1]/nu0)**2*phase
  for kind in ['event']:
   arrays[kind][f'x{n}']=x
   cases=[(args.substeps,'responsive')]
   for stride,mode in cases:
    clock=np.r_[np.concatenate([np.linspace(aa,bb,stride+1)[:-1] for aa,bb in zip(u[:-1],u[1:])]),u[-1]];owners=np.repeat(np.arange(len(u)-1),stride);ids=np.arange(len(clock));assert np.array_equal(clock[::stride],u);dy=np.zeros(N,dtype=ld);out=[dy.copy()];led=[];t0=time.monotonic();minstock=1e99;maxocc=0.;bandpar=0.;status='COMPLETE';min_ref=1e99;den_min=1e99;max_initial_parity=0.;factor_s=0.;solve_s=0.
    for step,(i,t,t1) in enumerate(zip(owners,clock[:-1],clock[1:])):
     jj=i+1;dt=t1-t;mid=(t+t1)/2;C,E,pi,gg,pref,ar,rate,d,phase,bluefac=fields(mid,kind);prev=dy.copy();wt=np.ones(1)
     P=hats(x,(s['nu']-nu0)/d);em=P@(wt@s['emit'][i:jj])/scale;kap=wt@s['sink'][i:jj];bl=bluefac*(wt@s['outer'][i:jj,3]);kn=P@kap/(gg*phase*scale)
     if mode=='sourcefree':em*=0;kn*=0;bl=0
     if mode=='prescribed_net':em=P@(wt@s['net'][i:jj])/scale;kn*=0
     Aabs=np.diag(kn) if mode!='consistent' else (P*kap[None,:])@P.T/(gg*phase*scale)[None,:]
     L=C/pi[None,:];np.fill_diagonal(L,-L.sum(0));L[np.arange(N-1),np.arange(1,N)]+=rate[1:];L[np.arange(N),np.arange(N)]-=rate;L-=Aabs
     src0=(C*(ar[None,:]-ar[:,None])).sum(1)+em;src0[-1]+=bl
     A=np.eye(N)-dt*L;ix=int(np.argmax(pi));sumrow=np.ones(N)+dt*Aabs.sum(0);sumrow[0]+=dt*rate[0]
     rhs=prev+dt*src0;target=math.fsum(prev)+dt*(math.fsum(em)+bl)
     band=kind=='chain' and mode!='consistent'
     if band:
      ab=np.zeros((3,N));ab[1]=A.diagonal();ab[0,1:]=np.diag(A,1);ab[2,:-1]=np.diag(A,-1);unit=np.zeros(N);unit[ix]=1;z=solve_banded((1,1),ab,unit,check_finite=False);den=sumrow@z
      assert den>0
      def lin(b,tot):
       y=solve_banded((1,1),ab,b,check_finite=False);return y+z*((tot-sumrow@y)/den)
      dy=lin(rhs,target)
      if step in [0,len(ids)//2-1,len(ids)-2]:
       M=A.copy();bb=rhs.copy();M[ix]=sumrow;bb[ix]=target;bandpar=max(bandpar,rel(dy,solve(M,bb,check_finite=False)))
     else:
      t_start=time.perf_counter()
      if args.solver=='rank_one':
       factor=lu_factor(A,check_finite=False);unit=np.zeros(N);unit[ix]=1.;z=lu_solve(factor,unit,check_finite=False);den=math.fsum(sumrow*z)
       assert den>0 and np.isfinite(den);den_min=min(den_min,den)
       def lin(b,tot):
        y=lu_solve(factor,np.asarray(b,float),check_finite=False);return y+z*(float((ld(tot)-np.sum(sumrow.astype(ld)*y.astype(ld),dtype=ld))/ld(den)))
      else:
       M=A.copy();M[ix]=sumrow;factor=splu(csc_matrix(M)) if args.solver=='sparse' else lu_factor(M,check_finite=False)
       def lin(b,tot):
        b=b.copy();b[ix]=tot;return factor.solve(b) if args.solver=='sparse' else lu_solve(factor,b,check_finite=False)
      factor_s+=time.perf_counter()-t_start
      t_start=time.perf_counter();dy=lin(rhs,target).astype(ld);solve_s+=time.perf_counter()-t_start
      if args.solver=='rank_one' and step in [0,len(ids)//2-1,len(ids)-2]:
       M=A.copy();M[ix]=sumrow;bb=rhs.copy();bb[ix]=target
       max_initial_parity=max(max_initial_parity,rel(dy,solve(M,np.asarray(bb,float),check_finite=False)))
     Cld=C.astype(ld);pld=pi.astype(ld);ald=ar.astype(ld);rld=rate.astype(ld);kld=kn.astype(ld);eld=em.astype(ld);xld=x.astype(ld)
     def act(v):
      ac=ald+v/pld;F=edge_action(Cld,ac);co=F.sum(1,dtype=ld);ad=-rld*v;ad[:-1]+=rld[1:]*v[1:];ad[-1]+=ld(bl);atom=eld-kld*v
      return co,ad,atom,F,ac
     for _ in range(2):
      co,ad,atom,F,ac=act(dy);rr=projected_residual(prev,dy,co,ad,atom,dt,bl,rate[0],ix);tot=rr[ix];t_start=time.perf_counter();dy+=lin(rr,tot).astype(ld);solve_s+=time.perf_counter()-t_start
     co,ad,atom,F,ac=act(dy);p1=fields(t1,kind)[4];full=p1+dy
     if min(full)<=0 or not np.isfinite(full).all():
      status='REFUSED_NONPOSITIVE';print(kind,n,stride,mode,status,step,float(full.min()),flush=True);break
     minstock=min(minstock,float(full.min()));maxocc=max(maxocc,float(max(full/(phase*gg))))
     ii,jj=np.triu_indices(N,1);ec=ld(dt)*np.sum((xld[ii]-xld[jj])*F[ii,jj],dtype=ld);direct=-ld(dt)*np.sum(E.astype(ld)*(ac-ac[ix]),dtype=ld) if kind!='graph' else ec
     # Independent gross-scale budgets for actual source, flux and energy. Use compensated sums.
     dn=np.sum(dy-prev,dtype=ld);nb=ld(dt)*(ld(bl)-rld[0]*dy[0]);na=ld(dt)*np.sum(atom,dtype=ld);nr=abs(dn-nb-na)/max(abs(nb)+dt*np.sum(abs(atom))+np.sum(abs(dy-prev)),1e-300)
     en=np.sum(xld*(dy-prev),dtype=ld);ea=ld(dt)*np.sum(xld*atom,dtype=ld);ed=ld(dt)*np.sum(xld*ad,dtype=ld);er=abs(en-ea-ed-ec)/max(abs(ea)+abs(ed)+abs(ec),1e-300)
     absorption=ld(dt)*np.sum(kld*dy,dtype=ld);led.append([ec*h*d/e,direct*h*d/e,na,nb,nr,er,ea*h*d/e,ed*h*d/e,dt*math.fsum(em),absorption,dt*bl,dt*rate[0]*dy[0]])
     out.append(dy.copy())
    out=np.array(out);led=np.asarray(led).reshape(-1,12);tag=f'{n}_{mode}_{stride}';arrays[kind][tag+'_u']=clock[:len(out)];arrays[kind][tag+'_dy']=out;arrays[kind][tag+'_ledger']=led
    row=dict(n=n,kind=kind,mode=mode,substeps=stride,epsilon=args.epsilon,nodes=N,steps=len(led),status=status,solver=args.solver,seconds=time.monotonic()-t0,banded=band,banded_dense_max_relative=bandpar,rank_den_min=den_min if args.solver=="rank_one" else None,rank_initial_parity=max_initial_parity,factor_seconds=factor_s,solve_seconds=solve_s,min_scaled_stock=minstock,max_occupation=maxocc)
    if len(led):
     row.update(collision_eV_H=float(led[:,0].sum()*scale),direct_eV_H=float(led[:,1].sum()*scale),energy_row_gross_relative=float(np.sum(abs(led[:,0]-led[:,1]))/max(np.sum(abs(led[:,1])),1e-300)),net_atom_photons_H=float(led[:,2].sum()*scale),net_boundary_photons_H=float(led[:,3].sum()*scale),terminal_departure_photons_H=float(out[-1].sum()*scale),gross_emission_photons_H=float(led[:,8].sum()*scale),absorption_photons_H=float(led[:,9].sum()*scale),blue_photons_H=float(led[:,10].sum()*scale),red_photons_H=float(led[:,11].sum()*scale),number_ledger_relative=float(max(led[:,4])),energy_ledger_relative=float(max(led[:,5])))
     assert max(row['number_ledger_relative'],row['energy_ledger_relative'])<1e-5
    rows.append(row);print(row,flush=True)
 for kind,a0 in arrays.items():np.savez_compressed(args.out/'TRAJECTORY.npz',**a0)
 out=dict(rows=rows,source_sha=sha(D.parent/'r118c4af_positive_source/SOURCE.npz'),source_meta_sha=sha(D.parent/'r118c4af_positive_source/SOURCE.json'),positive_sha=sha(args.graph_dir/'LIFTED.npz'),compressed_sha=sha(Y0/'SPARSE.npz') if args.epsilon is not None else None,substeps=args.substeps,epsilon=args.epsilon,adapter_sha=sha(Path(__file__)),geometry_sha=sha(geo),history_sha=sha(hist),scale_photons_H=scale,precision='longdouble_physical_residual_and_state',scope='actual initial-value extended residual adapter; binary64 rank-one LU, longdouble state and flux ledger; fixed source/exterior/clock')
 (args.out/'RESULT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
def load(p):return json.loads(p.read_text())
if __name__=='__main__':main()
