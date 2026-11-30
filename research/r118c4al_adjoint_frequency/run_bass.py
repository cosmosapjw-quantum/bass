from pathlib import Path
import numpy as np,json,subprocess as sp,os,time,hashlib,sys,concurrent.futures
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ak_angular_goal';R=Path.home()/'Downloads/htt_r109_original_rec';env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,o):p.write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
def run(args,log,timeout):
 st=time.monotonic()
 with log.open('w') as f:
  try:rc=sp.run(args,env=env,stdout=f,stderr=sp.STDOUT,timeout=timeout).returncode
  except sp.TimeoutExpired:rc=124
 return dict(command=args,exit=rc,seconds=time.monotonic()-st,log_sha=sha(log))
def main():
 with concurrent.futures.ThreadPoolExecutor(2) as ex:
  dual=list(ex.map(lambda n:run([sys.executable,str(D/'adjoint.py'),str(n)],D/f'DUAL_{n}.log',600),[8,16]))
 put(D/'DUAL_RUNS.json',dual);print('DUAL',dual,flush=True)
 assert dual[0]['exit']==0
 j=json.loads((D/'DUAL_8.json').read_text());sel={k:v['selected'] for k,v in j['ranks'].items()};put(D/'SELECTION.json',dict(source=sha(D/'DUAL_8.json'),pairs=sel,scope='32 of 459 native pairs per state from n8 goal-weighted gross edge indicator; n16 mesh held out from selection'))
 states=json.loads((D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json').read_text())['states'][1:];p=D/'adaptive';p.mkdir()
 def comp(q):
  name=q['name'];z=run([sys.executable,str(D/'event_compiler.py'),'--rec',str(R),'--out',str(p/name),'--workers','2','--temperature',str(q['T']),'--neutral',str(q['nHI']),'--levels','8','16','--selection',str(D/'SELECTION.json'),'--state',name],p/(name+'.log'),900);z.update(name=name);print(z,flush=True);return z
 with concurrent.futures.ThreadPoolExecutor(3) as ex:rows=list(ex.map(comp,states))
 put(D/'COMPILE.json',rows)
 if any(z['exit'] for z in rows):return
 arr={}
 for q in states:
  name=q['name'];a=np.load(p/name/'EVENT.npz');old=np.load(Y/'joint'/name/'EVENT.npz')
  for k in ['pairs','x8','x16','temperature','neutral','nu0','dnu','z0']:assert np.array_equal(a[k],old[k]),(name,k)
  assert int(a['selected_count'])==32
  for n in [8,16]:arr[f'{name}_{n}_L']=a[f'S{n}'];arr[f'{name}_{n}_x']=a[f'x{n}']
 np.savez_compressed(p/'LIFTED.npz',**arr)
 def temporal(n):
  out=D/'runs'/f'adaptive_{n}';out.parent.mkdir(exist_ok=True);z=run([sys.executable,str(D/'temporal.py'),'--lane','adaptive','--n',str(n),'--substeps','2','--solver','rank_one','--out',str(out)],D/f'ADAPTIVE_{n}.log',600);z.update(n=n);print(z,flush=True);return z
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(temporal,[8,16]))
 put(D/'RUNS.json',rows)
if __name__=='__main__':main()
