from pathlib import Path
import subprocess as sp,sys,os,time,json,hashlib,concurrent.futures
D=Path(__file__).resolve().parent;env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(a,log,cap):
 t=time.monotonic()
 with log.open('w') as f:
  try:rc=sp.run(a,env=env,stdout=f,stderr=sp.STDOUT,timeout=cap).returncode
  except sp.TimeoutExpired:rc=124
 return dict(command=a,exit=rc,seconds=time.monotonic()-t,log_sha=hashlib.sha256(log.read_bytes()).hexdigest())
def put(p,x):p.write_text(json.dumps(x,indent=2)+'\n')
def main():
 assert run([sys.executable,str(D/'test_robust.py')],D/'TEST.log',30)['exit']==0
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(lambda n:run([sys.executable,str(D/'weights.py'),str(n)],D/f'WEIGHT_{n}.log',600),[8,16]))
 put(D/'WEIGHT_RUNS.json',rows);assert all(x['exit']==0 for x in rows)
 a=run([sys.executable,str(D/'robust.py')],D/'ROBUST.log',180);put(D/'ASSEMBLE_RUN.json',a);assert a['exit']==0
 def go(n):
  p=D/'runs'/f'robust_{n}';p.parent.mkdir(exist_ok=True);r=run([sys.executable,str(D/'temporal.py'),'--lane','robust','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(p)],D/f'ROBUST_{n}.log',600);r['n']=n;return r
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(go,[8,16]))
 put(D/'RUNS.json',rows);assert all(r['exit']==0 for r in rows)
if __name__=='__main__':main()
