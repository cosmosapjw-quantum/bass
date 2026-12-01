from pathlib import Path
import subprocess as sp,sys,os,json,hashlib,time,concurrent.futures as cf
D=Path(__file__).resolve().parent;REC=Path.home()/'Downloads/htt_r109_original_rec';env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'}
def run(cmd,label,cap):
 p=D/(label+'.log');start=time.monotonic()
 with p.open('w') as f:
  try:rc=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=cap).returncode
  except sp.TimeoutExpired:rc=124
 row=dict(label=label,command=cmd,exit=rc,wall_seconds=time.monotonic()-start,sha=hashlib.sha256(p.read_bytes()).hexdigest())
 with (D/'CAMPAIGN.jsonl').open('a') as f:f.write(json.dumps(row)+'\n')
 print(row,flush=True);assert rc==0,label
def main():
 run([sys.executable,str(D/'rank.py')],'RANK',120)
 def job(p,order=7,base='base'):
  s=json.loads(p.read_text())['state'];run([sys.executable,str(D/'central_compiler.py'),'--lane','breakpoint','--rec',str(REC),'--out',str(D/base/p.stem),'--workers','1','--temperature',str(s['T']),'--neutral',str(s['nHI']),'--levels','8','16','--pool',str(p),'--order',str(order),'--angular-mul','1'],p.stem+'_COMPILE'+('_15' if order==15 else ''),450 if order==15 else 300)
 with cf.ThreadPoolExecutor(2) as ex:list(ex.map(job,sorted((D/'pools').glob('*.json'))))
 job(D/'pools/state0.json',15,'higher')
 run([sys.executable,str(D/'order_check.py')],'ORDER',60)
 run([sys.executable,str(D/'rebase.py')],'REBASE',60)
 with cf.ThreadPoolExecutor(2) as ex:list(ex.map(lambda n:run([sys.executable,str(D/'temporal.py'),'--lane','rebase','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(D/'runs'/f'rebase_{n}')],f'REPLAY_{n}',240),[8,16]))
 with cf.ThreadPoolExecutor(3) as ex:
  jobs=[ex.submit(run,[sys.executable,str(D/'refresh.py'),str(n),'final'],f'FINAL_DUAL_{n}',300) for n in [8,16]]
  jobs.append(ex.submit(run,[sys.executable,str(D/'moments.py')],'MOMENTS',120))
  for job in jobs:job.result()
if __name__=='__main__':main()
