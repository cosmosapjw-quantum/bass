"""Source-preserving n16 refinement with new upper-T control, no source rate refit."""
from pathlib import Path
import json,hashlib,subprocess as sp,sys,os,concurrent.futures,time,numpy as np
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ag_nonlocal_closure';W=D.parent/'r118c4ae_weak_recoil';R=Path.home()/'Downloads/htt_r109_original_rec';B=D.parent/'r118c4aa_calibrated_source'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def main():
 src=Y/'event_compiler.py';s=src.read_text();a='assert levels==[1,2,4,8]';assert s.count(a)==1
 s=s.replace(a,'assert levels in ([8,16],[2,4,8,16])')
 comp=D/'event_compiler.py';comp.write_text(s)
 srcw=W/'weak_compiler.py';sw=srcw.read_text();assert sw.count(a)==1
 weak=D/'weak_compiler.py';weak.write_text(sw.replace(a,'assert levels==[8,16]'))
 bind=json.loads((B/'SOURCE_BINDING.json').read_text());states=bind['states'][1:];assert len(states)==3
 hot=dict(name='hot_guard',index=None,T=states[0]['Tr'],nHI=states[0]['nHI'],Tr=states[0]['Tr'])
 cases=[(q,comp,[8,16],q['name']) for q in states]+[(hot,comp,[2,4,8,16],'hot_guard'),(states[1],weak,[8,16],'weak_state886')]
 def run(case):
  q,src,l,name=case;args=[sys.executable,str(src),'--rec',str(R),'--out',str(D/name),'--workers','2','--temperature',str(q['T']),'--neutral',str(q['nHI']),'--levels',*map(str,l)]
  st=time.monotonic()
  with (D/(name+'.log')).open('w') as f:rc=sp.run(args,env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},stdout=f,stderr=sp.STDOUT,timeout=420).returncode
  assert rc==0,(name,rc)
  path=D/name/('WEAK.npz' if src==weak else 'EVENT.npz')
  return dict(name=name,command=args,seconds=time.monotonic()-st,exit=rc,output_sha=sha(path))
 with concurrent.futures.ThreadPoolExecutor(2) as ex:executions=list(ex.map(run,cases))
 out={};rows=[]
 rel=lambda a,b:float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
 for q in states+[hot]:
  name=q['name'];a=np.load(D/name/'EVENT.npz')
  if name!='hot_guard':
   old=np.load(Y/name/'EVENT.npz');assert all(np.array_equal(a[k],old[k]) for k in ['pairs','mass','m2','x8','S8','E8','M8'])
  x,y=a['x8'],a['x16'];j=np.clip(np.searchsorted(x,y,side='right')-1,0,len(x)-2);f=(y-x[j])/(x[j+1]-x[j]);P=np.zeros((len(y),len(x)));P[np.arange(len(y)),j]=1-f;P[np.arange(len(y)),j+1]=f
  L=a['S16'];b=a['E16'];assert np.max(L-np.diag(L.diagonal()))<=0
  err=rel(L@y,b);restriction=rel(P.T@b,a['E8']);assert max(err,restriction)<1e-10
  row=dict(name=name,nodes=len(y),edges=int(np.count_nonzero(np.triu(L,1))),energy_row=err,coarse_energy_row=restriction,constant_defect=float(np.max(abs(L.sum(0)))/np.max(abs(L))))
  if name=='state886':
   w=np.load(D/'weak_state886/WEAK.npz');assert np.array_equal(a['mass'],w['mass']) and np.array_equal(y,w['x16']);w0=np.load(W/name/'WEAK.npz')
   row['weak_galerkin']=rel(P.T@w['S16']@P,w0['S8'])
   C=a['S16'];S=w['S16'];row['event_weak_min_scaled']=float(np.linalg.eigvalsh(C-S)[0]/np.linalg.norm(C,2))
   assert row['weak_galerkin']<1e-10 and row['event_weak_min_scaled']>-1e-10
  rows.append(row)
  for n in ([2,4,8,16] if name=='hot_guard' else [8,16]):
   out[f'{name}_{n}_L']=a[f'S{n}'];out[f'{name}_{n}_x']=a[f'x{n}']
  print(row,flush=True)
 np.savez_compressed(D/'REFINED.npz',**out);put(D/'REFINED.json',dict(rows=rows,executions=executions,hot=hot,source_sha=sha(src),weak_source_sha=sha(srcw),compiler_sha=sha(comp),refined_sha=sha(D/'REFINED.npz'),scope='fixed source quadrature, nested frequency basis; exact n8 parity; hot calibration only'))
if __name__=='__main__':main()
