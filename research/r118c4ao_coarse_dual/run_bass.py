from pathlib import Path
import os,sys,subprocess as sp,concurrent.futures,time,json,hashlib
D=Path(__file__).resolve().parent;R=Path.home()/'Downloads/htt_r109_original_rec';env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(a,log,cap):
 t=time.monotonic()
 with log.open('w') as f:
  try:rc=sp.run(a,env=env,stdout=f,stderr=sp.STDOUT,timeout=cap).returncode
  except sp.TimeoutExpired:rc=124
 return dict(command=a,exit=rc,seconds=time.monotonic()-t,log_sha=hashlib.sha256(log.read_bytes()).hexdigest())
def put(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def comp(lane,s,workers):
 name=s['name'];p=D/lane;p.mkdir(exist_ok=True)
 z=run([sys.executable,str(D/'compiler.py'),'--lane',lane,'--rec',str(R),'--out',str(p/name),'--workers',str(workers),'--temperature',str(s['T']),'--neutral',str(s['nHI']),'--levels','8','16'],p/(name+'.log'),1000);z.update(lane=lane,name=name);print(z,flush=True);return z
def main():
 states=json.loads((D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json').read_text())['states'][1:];new=json.loads((D/'THEORY_CHECK.json').read_text())['new_state'];states.append(new)
 def wt(n):return run([sys.executable,str(D/'coarse_dual.py'),str(n)],D/f'WEIGHT_{n}.log',600)
 with concurrent.futures.ThreadPoolExecutor(7) as ex:
  f=[ex.submit(wt,n) for n in [8,16]];g=[ex.submit(comp,'low',s,3) for s in states];g.append(ex.submit(comp,'angular',new,3))
  w=[x.result() for x in f];r=[x.result() for x in g]
 put(D/'WEIGHT_RUNS.json',w);put(D/'COMPILE_PILOT.json',r);assert all(x['exit']==0 for x in w+r)
 s=run([sys.executable,str(D/'select_pairs.py')],D/'SELECTION.log',180);put(D/'SELECT_RUN.json',s);assert s['exit']==0
 # Only now calculate new state's fine reference. No fine labels consumed by selection.
 v=comp('joint',new,6);put(D/'HOLDOUT_FINE_RUN.json',v);assert v['exit']==0
 a=run([sys.executable,str(D/'assemble_validate.py')],D/'VALIDATION.log',180);put(D/'VALIDATION_RUN.json',a);assert a['exit']==0
 def go(n):
  p=D/'runs'/f'pilot_{n}';p.parent.mkdir(exist_ok=True);z=run([sys.executable,str(D/'temporal.py'),'--lane','pilot','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(p)],D/f'PILOT_{n}.log',600);z['n']=n;return z
 with concurrent.futures.ThreadPoolExecutor(2) as ex:r=list(ex.map(go,[8,16]))
 put(D/'RUNS.json',r);assert all(x['exit']==0 for x in r)
if __name__=='__main__':main()
