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
def phase1():
 with cf.ThreadPoolExecutor(2) as ex:list(ex.map(lambda n:run([sys.executable,str(D/'refresh.py'),str(n)],f'REFRESH_{n}',240),[8,16]))
 run([sys.executable,str(D/'rank.py')],'RANK',120)
def phase2():
 def job(p):
  s=json.loads(p.read_text())['state'];run([sys.executable,str(D/'collapsed_compiler.py'),'--lane','breakpoint','--rec',str(REC),'--out',str(D/'base'/p.stem),'--workers','1','--temperature',str(s['T']),'--neutral',str(s['nHI']),'--levels','8','16','--pool',str(p),'--order','7','--angular-mul','1','--state',s['name']],p.stem+'_COMPILE',240)
 with cf.ThreadPoolExecutor(2) as ex:list(ex.map(job,sorted((D/'pools').glob('*.json'))))
 run([sys.executable,str(D/'rebase.py')],'REBASE',60)
 with cf.ThreadPoolExecutor(2) as ex:list(ex.map(lambda n:run([sys.executable,str(D/'temporal.py'),'--lane','rebase','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(D/'runs'/f'rebase_{n}')],f'REPLAY_{n}',240),[8,16]))
def phase3():
 with cf.ThreadPoolExecutor(2) as ex:list(ex.map(lambda n:run([sys.executable,str(D/'refresh.py'),str(n),'final'],f'FINAL_DUAL_{n}',240),[8,16]))
 run([sys.executable,str(D/'spectral.py')],'SPECTRAL',120)
if __name__=='__main__':
 phase1();phase2();phase3()
