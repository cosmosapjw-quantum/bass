"""Offline source-bound export. No changes to upstream worktrees."""
import os,sys,json,hashlib,inspect,textwrap
from pathlib import Path
import numpy as np
from scipy.constants import c,h,e
W=Path(__file__).resolve().parents[2];Q=Path(__file__).resolve().parent;D=W/'rust/bass_integrated/data'
B=Path.home()/'worktrees/bass-r109-native-20261124'
R=Path.home()/'Downloads/htt_r109_original_rec'
P=B/'research/r118c4bc_live_graph'
O=B/'research/bass_independent_20261201'
RD=R/'research/rec_causal_preparation_20261201'
sys.path[:0]=[str(RD),str(R/'src'),str(O)]
import graph_live as gl
import extend,causal_preparation as m,finite_provider as f
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
manifest={}
def write(name,arrays,paths):
 p=D/name
 with p.open('wb') as g:
  for a in arrays:g.write(np.asarray(a,dtype='<f8').tobytes())
 manifest[name]=dict(sha=sha(p),bytes=p.stat().st_size,inputs={str(x):sha(x) for x in paths})
def den(z):return float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral'])
def parents(n):
 states=['state0','state886','state1329','state1773']
 paths=[];arr=[np.array([4,len(np.load(P/'rebase/state0/EVENT.npz')[f'x{n}'])])]
 for j,name in enumerate(states):
  p=P/'rebase'/name/'EVENT.npz';old=np.load(p);x=old[f'x{n}'];N=len(x)
  if j==0:arr.append(x)
  a=B/'research'/('r118c4ao_coarse_dual' if name=='state1329' else 'r118c4am_signed_pairs')/'joint'/name/'EVENT.npz';joint=np.load(a)
  b=Q/'parents'/name/'REFERENCE.npz';ref=np.load(b)
  wt=P/'final_dual'/f'WEIGHT_{n}.npz';z=np.load(wt)
  ww=np.zeros(N*N);ww[z['edge_i']*N+z['edge_j']]=z['W_hold'] if name=='state1329' else z['W'][np.flatnonzero(z['state_names']==name)[0]]
  assert np.array_equal(x,joint[f'x{n}']);dd=den(old);assert abs(den(joint)/dd-1)<1e-14;assert abs(den(ref)/dd-1)<1e-14
  C=-old[f'S{n}']/dd;np.fill_diagonal(C,0)
  assert np.min(C)>=0 and np.array_equal(C,C.T)
  arr.extend([np.array([int(name[5:]),float(old['temperature']),np.sum(old['m2'])/dd]),C,old[f'E{n}']/dd,ww])
  for q,i in enumerate(ref['indices']):
   i=int(i);ptr=joint[f'ptr{n}'];sl=slice(ptr[i],ptr[i+1])
   arr.append([i])
   for ids,vs,E,M in [(joint[f'edges{n}'][sl],joint[f'values{n}'][sl],joint[f'parentE{n}'][i],joint['m2'][i]),(ref[f'hi_{q}_{n}_edges'],ref[f'hi_{q}_{n}_values'],ref[f'hi_{q}_{n}_E'],ref[f'hi_{q}_m2']),(ref[f'lo_{q}_{n}_edges'],ref[f'lo_{q}_{n}_values'],ref[f'lo_{q}_{n}_E'],ref[f'lo_{q}_m2'])]:
    arr.extend([[len(ids),float(M)/dd],ids,vs/dd,E/dd])
  paths.extend([p,a,b,wt])
 write(f'parents{n}.bin',arr,paths)
def live():
 fn0=textwrap.dedent(inspect.getsource(m.HotProblem.live_block))
 key='return dict(y=y,O=O/FS,';assert fn0.count(key)==1
 fn0=fn0.replace(key,'return dict(debug=dict(C=C,pi=pi,rate=rate,P0=P0,V=V,F0=F0,F1=F1,ar=ar,bl=bl,scale=scale,ix=ix,dt=dt,d=d,full=full),y=y,O=O/FS,')
 ns=dict(m.HotProblem.live_block.__globals__);exec(compile(fn0,'frozen_source_factors','exec'),ns);fn=ns['live_block']
 for prov in ['canonical','finite20']:
  p,src,A,n,x,t,y,geo,pre_sha=extend.prepare('capacity_32_s0.0006_p1',16,1)
  g=gl.bind_graph(p,'BC')
  if prov=='finite20':f.bind(p,20,ret=True)
  path=O/f'LIVE_BC_{prov}.npz';j=json.loads(path.with_suffix('.json').read_text());assert sha(path)==j['raw_sha'];raw=np.load(path);N=j['accepted'];A[n:n+N]=raw['history']
  st=[next((int(v['name'][5:]) for v in p.states if v['T']==T),-1) if i<3 else -1 for i,T in enumerate(p.Ts)]
  arr=[[N,len(p.x),len(p.Ts)],p.x,p.Ts,st,*p.K]
  for q in range(N):
   i=n+q+1;l,r=p.he[i-1:i+1];u=(l+r)/2;dt=r-l;xp,xn=raw['x'][q:q+2];tp,tn=raw['T_K'][q:q+2]/3000
   J=np.einsum('kjm,mrc->kjrc',p.m0.L,p.moments(i,A))
   z=fn(p,i,xp,xn,tp,tn,J,raw['dy'][q],A,'capture');a=z['debug'];rel=np.linalg.norm(z['y']-raw['dy'][q+1])/np.linalg.norm(z['y']);assert rel<1e-9,rel
   T=1500*(tp+tn);fac=p.nh0*np.exp(-3*u)*(1-(xp+xn)/2)/p.H(u)
   k=min(len(p.Ts)-2,max(0,int(np.searchsorted(p.Ts,T)-1)));t=(T-p.Ts[k])/(p.Ts[k+1]-p.Ts[k])
   assert np.linalg.norm(a['C']-fac*((1-t)*p.K[k]+t*p.K[k+1]))<=1e-14*np.linalg.norm(a['C'])
   arr.extend([[dt,a['ix'],a['scale'],a['bl'],a['d'],k,t,fac],a['pi'],a['rate'],a['P0'],a['V'],a['F0'],a['F1'],a['ar'],a['full']-z['y'],raw['dy'][q],raw['dy'][q+1]])
   print(prov,q+1,rel,flush=True)
  write(f'live_{prov}.bin',arr,[path,path.with_suffix('.json'),*[Path(z['path']) for z in g],RD/'extend.py',RD/'causal_preparation.py',RD/'finite_provider.py'])
  manifest[f'live_{prov}.bin']['pre_sha']=pre_sha
for n in [8,16]:parents(n)
live()
(Q/'GRAPH_INPUT.json').write_text(json.dumps(manifest,indent=2)+'\n')
