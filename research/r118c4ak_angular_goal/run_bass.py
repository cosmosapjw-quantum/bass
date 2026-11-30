from pathlib import Path
import numpy as np, json, subprocess as sp,os,time,hashlib,sys,concurrent.futures
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4aj_quadrature_schur';R=Path.home()/'Downloads/htt_r109_original_rec'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,o):p.write_text(json.dumps(o,indent=2,allow_nan=False)+'\n')
env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(args,log,timeout):
 st=time.monotonic()
 with log.open('w') as f:
  try:rc=sp.run(args,env=env,stdout=f,stderr=sp.STDOUT,timeout=timeout).returncode
  except sp.TimeoutExpired:rc=124
 return dict(command=args,exit=rc,seconds=time.monotonic()-st,log_sha=sha(log))
def main():
 states=json.loads((D.parent/'r118c4aa_calibrated_source/SOURCE_BINDING.json').read_text())['states'][1:]
 for lane in ['angular','joint']:(D/lane).mkdir()
 def comp(item):
  lane,q=item;name=q['name'];p=D/lane
  z=run([sys.executable,str(D/'event_compiler.py'),'--lane',lane,'--rec',str(R),'--out',str(p/name),'--workers','2','--temperature',str(q['T']),'--neutral',str(q['nHI']),'--levels','8','16'],p/(name+'.log'),900)
  z.update(lane=lane,name=name);print(z,flush=True);return z
 with concurrent.futures.ThreadPoolExecutor(3) as ex:rows=list(ex.map(comp,[(l,q) for l in ['angular','joint'] for q in states]))
 put(D/'COMPILE.json',rows)
 for lane in ['angular','joint']:
  if any(x['exit'] for x in rows if x['lane']==lane):continue
  arr={}
  for q in states:
   name=q['name'];a=np.load(D/lane/name/'EVENT.npz');old=np.load(Y/name/'EVENT.npz')
   for k in ['pairs','x8','x16','temperature','neutral','nu0','dnu','z0']:assert np.array_equal(a[k],old[k]),(lane,name,k)
   for n in [8,16]:arr[f'{name}_{n}_L']=a[f'S{n}'];arr[f'{name}_{n}_x']=a[f'x{n}']
  np.savez_compressed(D/lane/'LIFTED.npz',**arr)
 def temporal(item):
  lane,n=item;out=D/'runs'/f'{lane}_{n}';out.parent.mkdir(exist_ok=True)
  z=run([sys.executable,str(D/'temporal.py'),'--lane',lane,'--n',str(n),'--substeps','2','--solver','rank_one','--out',str(out)],D/f'{lane}_{n}.log',600)
  z.update(lane=lane,n=n);print(z,flush=True);return z
 todo=[(l,n) for l in ['angular','joint'] if (D/l/'LIFTED.npz').exists() for n in [8,16]]
 with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(temporal,todo))
 put(D/'RUNS.json',rows)
if __name__=='__main__':main()
