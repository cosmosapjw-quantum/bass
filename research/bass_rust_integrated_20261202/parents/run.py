import subprocess,json,sys,os,hashlib,time,concurrent.futures as cf
from pathlib import Path
D=Path(__file__).resolve().parent
R=Path(sys.argv[1])
def run(p):
 st=json.loads(p.read_text())['state'];n=p.stem
 cmd=[sys.executable,str(D/'central_compiler.py'),'--rec',str(R),'--out',str(D/n),'--workers','3','--temperature',str(st['T']),'--neutral',str(st['nHI']),'--lane','breakpoint','--pool',str(p),'--order','7','--angular-mul','1','--levels','8','16']
 t=time.monotonic();log=D/(n+'.log')
 with log.open('w') as f:
  try:rc=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,timeout=480,env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1','PYTHONDONTWRITEBYTECODE':'1'}).returncode
  except subprocess.TimeoutExpired:rc=124
 z=dict(state=n,argv=cmd,exit=rc,seconds=time.monotonic()-t,log_sha=hashlib.sha256(log.read_bytes()).hexdigest())
 (D/(n+'_receipt.json')).write_text(json.dumps(z,indent=2)+'\n')
 print(z,flush=True)
 return rc
with cf.ThreadPoolExecutor(2) as x:r=list(x.map(run,sorted(D.glob('state[0-9]*.json'))))
assert not any(r)
