from pathlib import Path
import numpy as np,json,subprocess as sp,os,time,hashlib,sys,concurrent.futures
D=Path(__file__).resolve().parent;R=Path.home()/'Downloads/htt_r109_original_rec';env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,o):p.write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
def run(args,log,timeout):
 st=time.monotonic()
 with log.open('w') as f:
  try:rc=sp.run(args,env=env,stdout=f,stderr=sp.STDOUT,timeout=timeout).returncode
  except sp.TimeoutExpired:rc=124
 return dict(command=args,exit=rc,seconds=time.monotonic()-st,log_sha=sha(log))
def main():
 test=run([sys.executable,str(D/'test_pair.py')],D/'TEST.log',30);assert test['exit']==0
 states=json.loads((D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json').read_text())['states'][1:]
 for lane in ['angular','joint']:(D/lane).mkdir()
 def comp(item):
  lane,q=item;name=q['name'];p=D/lane
  z=run([sys.executable,str(D/'pair_compiler.py'),'--lane',lane,'--rec',str(R),'--out',str(p/name),'--workers','2','--temperature',str(q['T']),'--neutral',str(q['nHI']),'--levels','8','16'],p/(name+'.log'),1000);z.update(lane=lane,name=name);print(z,flush=True);return z
 def wt(n):
  return run([sys.executable,str(D/'weights.py'),str(n)],D/f'WEIGHT_{n}.log',600)
 # six independent kernels + saved adjoint weights, bounded to 14 worker cores
 with concurrent.futures.ThreadPoolExecutor(8) as ex:
  w=[ex.submit(wt,n) for n in [8,16]];r=[ex.submit(comp,(l,q)) for l in ['angular','joint'] for q in states]
  weights=[f.result() for f in w];rows=[f.result() for f in r]
 put(D/'WEIGHT_RUNS.json',weights);put(D/'COMPILE.json',rows)
 assert all(x['exit']==0 for x in weights+rows)
 a=run([sys.executable,str(D/'assemble.py')],D/'ASSEMBLE.log',180);put(D/'ASSEMBLE_RUN.json',a);assert a['exit']==0
 def temporal(n):
  out=D/'runs'/f'signed_{n}';out.parent.mkdir(exist_ok=True);z=run([sys.executable,str(D/'temporal.py'),'--lane','signed','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(out)],D/f'SIGNED_{n}.log',600);z.update(n=n);print(z,flush=True);return z
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(temporal,[8,16]))
 put(D/'RUNS.json',rows);assert all(x['exit']==0 for x in rows)
if __name__=='__main__':main()
