"""Compose analytic BASS owner with actual native coupled REI shear-direction source."""
from pathlib import Path
import numpy as np,json,hashlib,sys,textwrap
D=Path(__file__).resolve().parent;T=D.parent/'r118c4t_owner_spin';E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(a):return float(np.linalg.norm(a))
def rel(a,b):return norm(a-b)/max(norm(b),1e-300)
# Reuse exact verified C4T implementation, extracting only definitions and owner kernels.
s=(T/'study.py').read_text();ns={'__file__':str(T/'study.py'),'__name__':'prior_owner'};exec(compile(s[:s.index('def main():')],str(T/'study.py'),'exec'),ns)
z=np.load(T/'OWNER.npz');n,w,G=z['n'],z['w'],z['G'];Y0=z['Y'][:len(n)];a0=1/21;OL=.684908;OG=5.4437488671046486e-5;C=299792458.*6.6524587051e-29/2.1842852410855023e-18
q,wt,mass,cold=ns['particles'](n,w);ns.update(n=n,w=w,G=G,Y0=Y0,a0=a0,OL=OL,OG=OG,C=C,q=q,wt=wt,mass=mass,cold=cold)
a=s.index(' def radiation(');b=s.index(' rows=[];arr=',a);exec(compile(textwrap.dedent(s[a:b]),str(T/'study.py'),'exec'),ns)
matter,update,pack,unpack=ns['matter'],ns['update'],ns['pack'],ns['unpack']
def state0(g):
 c=np.zeros((3,25),complex);c[0,0]=np.sqrt(4*np.pi);return np.log(g[3]),g[4:9].copy(),g[9:18].reshape(3,3).copy(),c
def geom(g):return np.r_[np.log(g[3]),g[4:18]]
def replay(tab,g,d,initial):
 ns.update(base=tab,der=d);state=state0(g[0,0]);t=unpack(initial);rows=[];Y=[pack(state)];DY=[pack(t)];M=[]
 for k in range(4):
  dt=tab[2*k,10];a=tab[2*k,0];m=matter(a,state,t,2*k,0);half,dh=update(state,t,state,t,m,dt/2);hm=matter(tab[2*k+1,0],half,dh,2*k+1,0);new,dn=update(state,t,half,dh,hm,dt)
  for j,st,ref,mm in [(0,state,g[k,0],m),(1,half,g[k,1],hm),(2,new,g[k,2],matter(tab[2*k+2,0],new,dn,2*k+2,0))]:
   y=pack(st)[:15];r=geom(ref);rho,P,*_=mm;refP=np.array([[ref[19],ref[22],ref[23]],[ref[22],ref[20],ref[24]],[ref[23],ref[24],ref[21]]]);mg=rel(np.r_[rho,P.ravel()],np.r_[ref[18],refP.ravel()])
   rows.append(dict(step=k,stage=j,geometry_abs=float(np.max(abs(y-r))),matter_relative=mg));M.append(np.r_[rho,P.ravel()])
  state,t=new,dn;Y.append(pack(state));DY.append(pack(t))
 return np.array(Y),np.array(DY),rows
def main():
 capture=json.loads((D/'CAPTURE.json').read_text());assert all(x['exit']==0 for x in capture['runs'])
 tags=[0.,-.01,.01,-.003,.003];t={p:np.load(D/f'shear{p:+g}_geom.npz') for p in tags};base=t[0.]['table'];g=t[0.]['geom'];pr=[];arr={};states={}
 for p in tags:
  y,_,r=replay(t[p]['table'],t[p]['geom'],np.zeros_like(base),np.zeros(165));states[p]=y;pr.extend([dict(p=p,**a) for a in r]);arr[f'native_replay_{p:+g}']=y
  assert max(x['geometry_abs'] for x in r)<1e-11 and max(x['matter_relative'] for x in r)<1e-11
 ds=np.array([.01,0,0,0,.0075]);den=1-ds@ds/6;initial=np.zeros(165);initial[0]=ds@ds/(6*den);initial[1:6]=ds
 rows=[];dirs=[]
 for ep in [.01,.003]:
  d=(t[ep]['table'].astype(np.longdouble)-t[-ep]['table'].astype(np.longdouble))/(2*np.longdouble(ep));d=np.asarray(d,float);dirs.append(d)
  # initial and material-induced tangent separately, never subtract O(1) state tangents.
  y,j,r=replay(base,g,d,initial);_,feedback,_=replay(base,g,d,np.zeros(165));_,frozen,_=replay(base,g,np.zeros_like(d),initial)
  geo=lambda p:np.vstack([geom(t[p]['geom'][0,0]),*[geom(x[2]) for x in t[p]['geom']]])
  fd=(geo(ep)-geo(-ep))/(2*ep);skyfd=(states[ep]-states[-ep])/(2*ep)
  add=rel(j,feedback+frozen);assert add<1e-12
  row=dict(eps=ep,primal_geometry_max=max(x['geometry_abs'] for x in r),geometry_tangent_relative=rel(j[:,:15],fd),terminal_geometry_relative=rel(j[-1,:15],fd[-1]),sky_replay_tangent_relative=rel(j[:,15:],skyfd[:,15:]),terminal_feedback_blocks=[norm(feedback[-1,i:k]) for i,k in [(0,1),(1,6),(6,15),(15,165)]],terminal_total_blocks=[norm(j[-1,i:k]) for i,k in [(0,1),(1,6),(6,15),(15,165)]],linearity=add,source_column_norms=np.linalg.norm(d[:,1:10],axis=0).tolist())
  rows.append(row);arr[f'der_{ep:g}']=d;arr[f'jvp_{ep:g}']=j;arr[f'feedback_{ep:g}']=feedback;arr[f'frozen_{ep:g}']=frozen;arr[f'geometry_fd_{ep:g}']=fd;arr[f'sky_fd_{ep:g}']=skyfd;print(json.dumps(row),flush=True)
 cols=np.linalg.norm(dirs[0]-dirs[1],axis=0)/np.maximum(np.linalg.norm(dirs[0],axis=0),1e-300);out=dict(rows=rows,primal=pr,stage_column_convergence=cols.tolist(),feedback_convergence=rel(arr['feedback_0.003'],arr['feedback_0.01']),source_sha=sha(E/'instrumented_bridge.rs'),prior_sha=sha(T/'study.py'),capture_sha=sha(D/'CAPTURE.json'),scope='actual total directional REI response to initial shear parameter, source-equivalent BASS analytic propagation; material-only feedback as separate tangent. No arbitrary-state partial stage Jacobian or independently resolved tiny material contribution in total native FD.')
 np.savez_compressed(D/'COMPOSE.npz',**arr);(D/'COMPOSE.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='primal'},indent=2))
if __name__=='__main__':main()
