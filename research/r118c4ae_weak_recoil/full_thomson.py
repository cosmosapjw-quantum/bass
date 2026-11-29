"""Actual native spin l<=4 basis, full rest Thomson gain-minus-loss observable.
Controlled near-beam ensembles; loss difference explicitly evaluated, not guessed from angle.
"""
from pathlib import Path
import sys,json,hashlib,subprocess as sp,tempfile
import numpy as np
D=Path(__file__).resolve().parent;T=D.parent/'r118c4t_owner_spin';U=D.parent/'r118c4u_live_direction';B=D.parents[1]/'_rustcore'
sys.path.insert(0,str(U))
from spin import dyad,analyze
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(a):return float(np.linalg.norm(a))
def skew(v):return np.array([[0.,-v[2],v[1]],[v[2],0.,-v[0]],[-v[1],v[0],0.]])
def rot(axis,theta):
 K=skew(axis);return np.eye(3)+np.sin(theta)*K+2*np.sin(theta/2)**2*(K@K)
def tensor(t,p,theta,degree):
 a=np.cos(theta)*t+np.sin(theta)*p;b=-np.sin(theta)*t+np.cos(theta)*p
 return (1+degree)/2*np.outer(a,a)+(1-degree)/2*np.outer(b,b)
def main():
 z=np.load(T/'OWNER.npz');n=z['n'];w=z['w'];Y=z['Y'][:len(n)];assert Y.shape==(len(n),3,25)
 P=np.eye(3)-n[:,:,None]*n[:,None,:];t,p=dyad(n)
 def gain(J):return analyze(Y,1.5*P@J@P,n,w/(4*np.pi))
 E=[]
 for i in range(3):
  for j in range(i,3):
   a=np.zeros((3,3));a[i,j]=a[j,i]=1 if i==j else 1/np.sqrt(2);E.append(a)
 cols=np.array([gain(a).ravel() for a in E]).T;L=float(np.linalg.norm(np.r_[cols.real,cols.imag],2))
 rng=np.random.default_rng(1067);alln=[];cases=[]
 for case in range(12):
  pairs=[]
  for j in range(24):
   i=(case*11+5*j)%len(n);m=n[i].copy();m/=norm(m);tt=t[i].copy();tt-=m*(m@tt);tt/=norm(tt);pp=np.cross(m,tt);ax=pp
   sep=10**rng.uniform(-7,-1);weight=rng.uniform(.5,1.5);f=rng.uniform(.15,.85);theta0=-f*sep;theta1=(1-f)*sep
   kind=['aligned','opposed','mixed'][j%3];C0=weight*(1-f)*tensor(tt,pp,.13,.93);C1=weight*f*tensor(tt,pp,.13 if kind=='aligned' else .13+np.pi/2 if kind=='opposed' else .68,.93 if kind!='mixed' or j==0 else .35)
   R0=rot(ax,theta0);R1=rot(ax,theta1);X0=R0@C0@R0.T;X1=R1@C1@R1.T;J=X0+X1;M=C0+C1;K=skew(ax);S=theta0*C0+theta1*C1
   first=K@S-S@K;rem=2*(theta0**2*norm(C0)+theta1**2*norm(C1));bound=norm(first)+rem
   assert norm(M-J)<=bound+2e-15*weight
   dirs=np.stack([R0@m,R1@m,m]);start=len(alln);alln.extend(dirs);pairs.append(dict(kind=kind,sep=sep,w=weight,bound=bound,delta=M-J,J=J,M=M,X=np.stack([X0,X1,M]),dirs=dirs,start=start))
  cases.append(pairs)
 alln=np.array(alln);src=U/'basis.rs'
 with tempfile.TemporaryDirectory(prefix='c4ae_fullspin_') as tmp:
  tmp=Path(tmp);f=tmp/'directions.csv';np.savetxt(f,alln,delimiter=',',fmt='%.17e');exe=tmp/'basis';lib=B/'target/release/deps/libbianchi_rustcore.rlib'
  sp.run(['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(src),'-o',str(exe)],check=True,timeout=120);raw=sp.check_output([str(exe),'basis',str(f)],text=True,timeout=120);bs=sha(exe)
 yy=np.zeros((len(alln),3,25),complex)
 for line in raw.splitlines():
  a=line.split(',')
  if a[0]=='Y':yy[tuple(map(int,a[1:4]))]=complex(float(a[4]),float(a[5]))
 assert np.count_nonzero(yy)>0
 rows=[];arr={}
 for case,pairs in enumerate(cases):
  mass=sum(p['w'] for p in pairs);J=sum((p['J'] for p in pairs),np.zeros((3,3)))/mass;loss=np.zeros((3,25),complex)
  for p0 in pairs:
   i=p0['start'];basis=yy[i:i+3];X=p0['X'];n1=p0['dirs']
   a=analyze(basis[:2],X[:2],n1[:2],np.ones(2));b=analyze(basis[2:],X[2:],n1[2:],np.ones(1))
   p0['lossdelta']=b-a;p0['lossbound']=norm(b-a);loss+=a/mass
  ref=gain(J)-loss;refnorm=norm(ref);assert refnorm>0
  for eps in [1e-4,1e-6,1e-8]:
   budget=eps*refnorm;order=sorted(range(24),key=lambda i:L*pairs[i]['bound']+pairs[i]['lossbound']);sel=[];total=0.
   for j in order:
    b=(L*pairs[j]['bound']+pairs[j]['lossbound'])/mass
    if total+b<=budget:sel.append(j);total+=b
   for method,ids in [('full_bound',sel),('gain_only',sorted(range(24),key=lambda i:pairs[i]['bound'])[:len(sel)]),('angle_only',sorted(range(24),key=lambda i:pairs[i]['sep'])[:len(sel)])]:
    delta=sum((pairs[i]['delta'] for i in ids),np.zeros((3,3)))/mass;dl=sum((pairs[i]['lossdelta'] for i in ids),np.zeros((3,25),complex))/mass;Jnew=J+delta;err=gain(delta)-dl
    b=sum(L*pairs[i]['bound']+pairs[i]['lossbound'] for i in ids)/mass/refnorm
    assert np.min(np.linalg.eigvalsh(Jnew))>-1e-13 and abs(np.trace(Jnew)-1)<1e-13
    value=norm(err)/refnorm
    if method=='full_bound':assert b<=eps*(1+1e-14) and value<=eps+1e-14
    rows.append(dict(case=case,budget=eps,method=method,merged=len(ids),relative_full_error=value,relative_bound=b,pass_budget=bool(value<=eps+1e-14),loss_error_relative=norm(dl)/refnorm,gain_error_relative=norm(gain(delta))/refnorm))
    tag=f'{case}_{eps:g}_{method}';arr[tag+'_delta']=err;arr[tag+'_J']=Jnew
  arr[f'{case}_ref']=ref
 out=dict(rows=rows,source_sha=sha(T/'OWNER.npz'),basis_sha=sha(src),basis_binary_sha=bs,gain_norm=L,scope='finite native spin l<=4 rest Thomson full gain-minus-loss on controlled ensembles; gain bound plus explicitly evaluated exact represented local loss moment difference; no continuum transport bound')
 (D/'FULL_THOMSON.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(D/'FULL_THOMSON.npz',**arr)
 for ep in [1e-4,1e-6,1e-8]:
  for mode in ['full_bound','gain_only','angle_only']:
   q=[r for r in rows if r['budget']==ep and r['method']==mode];print(ep,mode,sum(r['merged'] for r in q),sum(r['pass_budget'] for r in q),max(r['relative_full_error'] for r in q),flush=True)
if __name__=='__main__':main()
