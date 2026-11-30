from pathlib import Path
import subprocess as sp,os,sys,time,json,hashlib,concurrent.futures
D=Path(__file__).resolve().parent;R=Path.home()/'Downloads/htt_r109_original_rec';env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(a,log,cap):
 t=time.monotonic()
 with log.open('w') as f:
  try:rc=sp.run(a,env=env,stdout=f,stderr=sp.STDOUT,timeout=cap).returncode
  except sp.TimeoutExpired:rc=124
 return dict(command=a,exit=rc,seconds=time.monotonic()-t,log_sha=hashlib.sha256(log.read_bytes()).hexdigest())
def go(s,ang):
 name=s['state']['name'];z=s['state'];p=D/f'angular{ang}';p.mkdir(exist_ok=True)
 r=run([sys.executable,str(D/'reference_compiler.py'),'--lane','breakpoint','--rec',str(R),'--out',str(p/name),'--workers','2','--temperature',str(z['T']),'--neutral',str(z['nHI']),'--levels','8','16','--pool',str(D/'pools'/f'{name}.json'),'--angular-mul',str(ang)],p/(name+'.log'),900);r.update(state=name,angular=ang);print(r,flush=True);return r
def main():
 for arg,log in [('test_same.py','TEST.log'),('reference.py pool','POOLS.log')]:
  if arg.endswith(' pool') and (D/'pools').exists():continue
  z=run([sys.executable]+[str(D/arg.split()[0])]+arg.split()[1:],D/log,60);assert z['exit']==0
 states=[json.loads(p.read_text()) for p in sorted((D/'pools').glob('*.json'))]
 with concurrent.futures.ThreadPoolExecutor(8) as ex:
  fs=[ex.submit(go,s,k) for s in states for k in [1,2]];rows=[f.result() for f in fs]
 (D/'COMPILE.json').write_text(json.dumps(rows,indent=2)+'\n');assert all(v['exit']==0 for v in rows)
 z=run([sys.executable,str(D/'reference.py'),'assemble'],D/'ASSEMBLE.log',180);assert z['exit']==0
 def hist(n):
  p=D/'runs'/f'rebase_{n}';p.parent.mkdir(exist_ok=True);z=run([sys.executable,str(D/'temporal.py'),'--lane','rebase','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(p)],D/f'REBASE_{n}.log',600);z['n']=n;return z
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(hist,[8,16]))
 (D/'RUNS.json').write_text(json.dumps(rows,indent=2)+'\n');assert all(v['exit']==0 for v in rows)
if __name__=='__main__':main()
