from pathlib import Path
import subprocess as sp,os,sys,time,json,hashlib,concurrent.futures
D=Path(__file__).resolve().parent;R=Path.home()/'Downloads/htt_r109_original_rec';env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(a,log,cap):
 t=time.monotonic()
 with log.open('w') as f:
  try:rc=sp.run(a,env=env,stdout=f,stderr=sp.STDOUT,timeout=cap).returncode
  except sp.TimeoutExpired:rc=124
 return dict(command=a,exit=rc,seconds=time.monotonic()-t,log_sha=hashlib.sha256(log.read_bytes()).hexdigest())
def go(p,path,order,angular,ymax):
 s=json.loads(p.read_text())['state'];z=run([sys.executable,str(D/'central_compiler.py'),'--lane','breakpoint','--rec',str(R),'--out',str(path),'--workers','2','--temperature',str(s['T']),'--neutral',str(s['nHI']),'--levels','8','16','--pool',str(p),'--order',str(order),'--angular-mul',str(angular),'--ymax',str(ymax)],D/(path.name+'_'+path.parent.name+'.log'),1200);z.update(state=s['name'],path=str(path),order=order,angular=angular,ymax=ymax);print(z,flush=True);return z
def main():
 for arg,log in [('test_central.py','TEST.log'),('assemble.py pool','POOLS.log')]:
  if arg.endswith(' pool') and (D/'pools').exists():continue
  z=run([sys.executable]+[str(D/arg.split()[0])]+arg.split()[1:],D/log,60);assert z['exit']==0
 jobs=[(p,D/'base'/p.stem,7,1,9) for p in sorted((D/'pools').glob('*.json'))]+[(D/'CENTRAL_POOL.json',D/l,o,a,y) for l,o,a,y in [('frequency15',15,1,9),('tail12',7,1,12),('angular2_tail12',7,2,12)]]
 with concurrent.futures.ThreadPoolExecutor(7) as ex:rows=list(ex.map(lambda v:go(*v),jobs))
 (D/'COMPILE.json').write_text(json.dumps(rows,indent=2)+'\n');assert all(v['exit']==0 for v in rows)
 z=run([sys.executable,str(D/'assemble.py'),'assemble'],D/'ASSEMBLE.log',180);assert z['exit']==0
 def hist(n):
  p=D/'runs'/f'rebase_{n}';p.parent.mkdir(exist_ok=True);z=run([sys.executable,str(D/'temporal.py'),'--lane','rebase','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(p)],D/f'REBASE_{n}.log',600);z['n']=n;return z
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(hist,[8,16]))
 (D/'RUNS.json').write_text(json.dumps(rows,indent=2)+'\n');assert all(v['exit']==0 for v in rows)
if __name__=='__main__':main()
