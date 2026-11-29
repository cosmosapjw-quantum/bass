"""Bounded serial execution packets; records observed commands, exit and hashes."""
from pathlib import Path
import subprocess as sp,sys,json,time,hashlib,os,argparse
D=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 pa=argparse.ArgumentParser();pa.add_argument('phase',choices=['C6','C7','C8']);a=pa.parse_args();rows=[]
 jobs=[]
 if a.phase=='C6':jobs.append(('compression',[sys.executable,str(D/'compression.py')],D/'SPARSE.log',None))
 cases={'C6':[(4,1,None),(8,1,None)],'C7':[(4,2,None),(8,2,None)],'C8':[(4,4,None),(8,4,None),(8,2,.01),(8,2,.1)]}[a.phase]
 for n,q,e in cases:
  name=f'n{n}_q{q}_'+('event' if e is None else f'e{e:g}');out=D/'runs'/name;out.mkdir(parents=True,exist_ok=True)
  cmd=[sys.executable,str(D/'temporal.py'),'--n',str(n),'--substeps',str(q),'--out',str(out)]
  if e is not None:cmd+=['--epsilon',str(e)]
  jobs.append((name,cmd,out/'run.log',out))
 for name,cmd,log,out in jobs:
  start=time.monotonic()
  with log.open('w') as f:r=sp.run(cmd,stdout=f,stderr=sp.STDOUT,env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'})
  row=dict(name=name,command=cmd,exit_code=r.returncode,seconds=time.monotonic()-start,log_sha256=sha(log),script_sha256=sha(Path(cmd[1])))
  if out and (out/'RESULT.json').exists():row.update(result_sha256=sha(out/'RESULT.json'),trajectory_sha256=sha(out/'TRAJECTORY.npz'))
  rows.append(row);(D/f'EXECUTIONS_{a.phase}.json').write_text(json.dumps(rows,indent=2)+'\n');print(json.dumps(row),flush=True)
  if r.returncode:raise SystemExit(r.returncode)
if __name__=='__main__':main()
