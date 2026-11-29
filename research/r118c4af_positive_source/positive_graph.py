"""Positive adjacent-only collision graph with the exact weak energy row.
Preserves linear-frequency action, not the full nonlocal Dirichlet form.
"""
from pathlib import Path
import numpy as np,json,hashlib,math
from scipy.linalg import solve,solve_banded
from scipy.constants import h,k
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ae_weak_recoil'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def chain(x,b):
 # Use nearer side of the dominant flux rather than subtracting two huge totals.
 ld=np.longdouble;l=-np.cumsum(b.astype(ld))[:-1];r=np.cumsum(b[::-1].astype(ld))[::-1][1:];j=int(np.argmax(np.maximum(l,r)))
 f=np.where(np.arange(len(l))<j,l,r);assert np.all(f>0)
 c=np.asarray(f/np.diff(x).astype(ld),float);N=len(x);S=np.zeros((N,N));ii=np.arange(N-1);S[ii,ii+1]=-c;S[ii+1,ii]=-c;np.fill_diagonal(S,-S.sum(0))
 return S,c
def energy(S,a):
 # Pair form avoids cancellation of a constant activity.
 return float(.5*np.sum(-S*(a[:,None]-a[None,:])**2))
def main():
 rows=[];arr={}
 for name in ['state0','state886','state1773','native_snapshot']:
  z=np.load(Y/name/'WEAK.npz')
  for n in ([1,2,4,8,0] if name=='native_snapshot' else [1,2,4,8]):
   x=z[f'x{n}'];S=z[f'S{n}'];b=z[f'E{n}'];L,c=chain(x,b);M2=z['m2'].sum();tag=f'{name}_{n}';assert c.min()>0 and rel(L@x,b)<1e-12 and abs(x@L@x-M2)/M2<1e-12
   e0=float(z['dnu']);T=float(z['temperature']);nu0=float(z['nu0']);faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];l,r=faces[:-1],faces[1:];pi=np.diff(faces)*(1+e0*x/nu0)**2*np.exp(-h*e0*x/(k*T));pi/=pi.sum()
   C=-L/pi[None,:];G=-S/pi[None,:];scale=max(np.max(abs(C)),np.max(abs(G)));C/=scale;G/=scale
   # A real signed weak off-diagonal yields a negative response at a zero stock.
   i,j=np.unravel_index(np.argmin(G-np.diag(G.diagonal())),G.shape);assert i!=j and G[i,j]<0
   y0=np.zeros(len(x));y0[j]=1.
   vals=[]
   for dt in [1e-4,.01,1.,100.]:
    A=np.eye(len(x))-dt*C;ab=np.zeros((3,len(x)));ab[1]=A.diagonal();ab[0,1:]=np.diag(A,1);ab[2,:-1]=np.diag(A,-1)
    y=solve_banded((1,1),ab,y0);ref=solve(A,y0);v=solve(np.eye(len(x))-dt*G,y0)
    assert y.min()>=0 and abs(y.sum()-1)<1e-12 and rel(y,ref)<1e-12
    a0=np.maximum(y0/pi,1e-300);a1=np.maximum(y/pi,1e-300)
    H0=float(np.sum(y0*np.log(a0)));H1=float(np.sum(y*np.log(a1)));assert H1<=H0+1e-12
    vals.append(dict(dt_scaled=dt,positive_min=float(y.min()),weak_min=float(v.min()),positive_number_defect=float(abs(y.sum()-1)),banded_dense_relative=rel(y,ref),relative_entropy_change=H1-H0,weak_negative_count=int(np.sum(v<0))))
   assert vals[0]['weak_negative_count']>0
   modes=[]
   for name0,a in [('linear',x),('quadratic',x*x),('cubic',x**3),('smooth',np.sin(x/4)),('localized',np.exp(-x*x/4))]:
    fs=energy(S,a);fl=energy(L,a);es=float(b@a);el=float((L@x)@a);gross=float(np.sum(abs(b*a)));modes.append(dict(mode=name0,weak_form=fs,positive_form=fl,form_ratio=fl/fs,energy_action_gross_error=abs(el-es)/max(gross,1e-300)))
   row=dict(source=name,n=n,nodes=len(x),min_edge_relative=float(c.min()/c.max()),energy_row_relative=rel(L@x,b),jump2_relative=float(abs(x@L@x-M2)/M2),weak_counterexample=[int(i),int(j)],tests=vals,modes=modes)
   arr[tag+'_L']=L;arr[tag+'_c']=c;arr[tag+'_pi']=pi;arr[tag+'_x']=x;rows.append(row);print(name,n,row['energy_row_relative'],vals[0]['weak_negative_count'],[q['form_ratio'] for q in modes],flush=True)
 (D/'POSITIVE.json').write_text(json.dumps(dict(rows=rows,inputs={name:sha(Y/name/'WEAK.npz') for name in ['state0','state886','state1773','native_snapshot']},scope='exact energy-row positive local graph on actual represented source quadrature; full form and trajectory not generally equal'),indent=2)+'\n');np.savez_compressed(D/'POSITIVE.npz',**arr)
if __name__=='__main__':main()
