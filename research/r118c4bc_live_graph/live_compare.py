"""Independent nonlinear graph-swap diagnostic on actual early REC inputs."""
from pathlib import Path
import json,numpy as np,hashlib,sys,subprocess as sp,os,time
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4bb_precision_parent'
REC=Path.home()/'Downloads/htt_r109_original_rec/research/r118c4bc_hot_capture'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 from concurrent.futures import ThreadPoolExecutor
 assert (REC/'hot.py').exists()
 def lane(tag,graph):
  p=D/tag;p.mkdir(exist_ok=False);cmd=[sys.executable,str(REC/'hot.py'),'--bass-graph',str(graph),'--label',tag,'--out',str(p)]
  start=time.monotonic()
  with (p/'RUN.log').open('w') as f:rc=sp.run(cmd,stdout=f,stderr=sp.STDOUT,env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},timeout=240).returncode
  assert rc==0,(tag,rc)
  z=json.loads((p/'HOT.json').read_text());assert z['raw_sha']==sha(p/'HOT.npz')
  return dict(tag=tag,command=cmd,exit=rc,seconds=time.monotonic()-start,report=z['rows'][0],raw_sha=z['raw_sha'])
 with ThreadPoolExecutor(2) as ex:rows=list(ex.map(lambda v:lane(*v),[('old_live',Y/'rebase'),('new_live',D/'rebase')]))
 n=min(v['report']['steps'] for v in rows);a=np.load(D/'old_live/HOT.npz');b=np.load(D/'new_live/HOT.npz')
 def get(z,k,tag):return z[tag+'_'+k][:n+1] if k!='history' else z[tag+'_'+k][:n]
 assert n>0
 diffs={}
 for k in ['x','T_K','dy','history']:
  x=get(a,k,'old_live');y=get(b,k,'new_live')
  if k!='history':assert np.array_equal(x[0],y[0])
  diffs[k]=dict(shape=list(x.shape),absolute_max=float(np.max(abs(x-y))),relative=float(np.linalg.norm(x-y)/max(np.linalg.norm(x),np.linalg.norm(y),1e-300)))
 p=[v['report']['rows'][:n] for v in rows]
 recoil=[sum(r['thermal']['recoil'] for r in l) for l in p];kin=[sum(r['kinetic'] for r in l) for l in p]
 out=dict(scope='Actual nonlinear live REC coupling of BB vs BC positive collision graph, original initial state and fixed external spacetime, effective capture and hot guard common. Only common accepted prefix, no fixed-owner bound transfer.',steps=n,rows=rows,differences=diffs,recoil=recoil,recoil_delta=recoil[1]-recoil[0],kinetic=kin,rec_source_sha=sha(REC/'hot.py'),thermal_math_sha=sha(REC/'thermal_math.py'),rec_commit=sp.check_output(['git','-C',str(REC.parent.parent),'rev-parse','HEAD'],text=True).strip())
 (D/'LIVE.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print('LIVE',n,diffs,recoil,kin,flush=True)
if __name__=='__main__':main()
