"""Frequency-only quadrature lift; preserve source, angles, domain, and grids."""
from pathlib import Path
import json,hashlib,subprocess as sp,sys,os,concurrent.futures,time,numpy as np
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ai_resolution';R=Path.home()/'Downloads/htt_r109_original_rec';B=D.parent/'r118c4aa_calibrated_source'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def main():
 src=Y/'event_compiler.py';s=src.read_text()
 edits=[
 ('par=SC.PRODUCTION_LANE;','par=SC.PRODUCTION_LANE|{k:SC.REFERENCE_LANE[k] for k in ("nu","nu_pole","ny")};'),
 ('par=PCC.PRODUCTION_LANE if core else EX.LANES["production"];','par=(PCC.PRODUCTION_LANE|{k:PCC.REFERENCE_LANE[k] for k in ("nb","nl","nv","nf")}) if core else (EX.LANES["production"]|{k:EX.LANES["reference"][k] for k in ("nb","nl","nv","nf")});')
 ]
 for a,b in edits:assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
 comp=D/'event_compiler.py';comp.write_text(s)
 bind=json.loads((B/'SOURCE_BINDING.json').read_text());states=bind['states'][1:];assert len(states)==3
 def run(q):
  name=q['name'];args=[sys.executable,str(comp),'--rec',str(R),'--out',str(D/name),'--workers','2','--temperature',str(q['T']),'--neutral',str(q['nHI']),'--levels','8','16']
  st=time.monotonic()
  with (D/(name+'.log')).open('w') as f:rc=sp.run(args,env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},stdout=f,stderr=sp.STDOUT,timeout=720).returncode
  assert rc==0,(name,rc)
  return dict(name=name,command=args,seconds=time.monotonic()-st,exit=rc,output_sha=sha(D/name/'EVENT.npz'))
 with concurrent.futures.ThreadPoolExecutor(2) as e:exe=list(e.map(run,states))
 arr={};rows=[]
 rel=lambda a,b:float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
 for q in states:
  name=q['name'];a=np.load(D/name/'EVENT.npz');b=np.load(Y/name/'EVENT.npz')
  for k in ['pairs','x8','x16','temperature','neutral','nu0','dnu','z0']:assert np.array_equal(a[k],b[k]),(name,k)
  row=dict(name=name,pairs=len(a['pairs']),mass_total_relative=float((sum(a['mass'])-sum(b['mass']))/sum(b['mass'])),jump2_total_relative=float((sum(a['m2'])-sum(b['m2']))/sum(b['m2'])),mass_l1_relative=float(np.sum(abs(a['mass']-b['mass']))/np.sum(abs(b['mass']))),jump2_l1_relative=float(np.sum(abs(a['m2']-b['m2']))/np.sum(abs(b['m2']))),levels=[])
  for n in [8,16]:
   x=a[f'x{n}'];L=a[f'S{n}'];E=a[f'E{n}'];old=b[f'S{n}'];eo=b[f'E{n}']
   assert np.max(L-np.diag(L.diagonal()))<=0
   r=rel(L@x,E);assert r<1e-10
   modes={k:float((v@L@v-v@old@v)/max(abs(v@old@v),1e-300)) for k,v in [('linear',x),('quadratic',x*x),('smooth',np.sin(x/4)),('localized',np.exp(-x*x/4)),('oscillatory',np.cos(1.3*x))]}
   row['levels'].append(dict(n=n,nodes=len(x),graph_relative=rel(L,old),energy_row_relative=rel(E,eo),row_defect=r,form_relative=modes))
   arr[f'{name}_{n}_L']=L;arr[f'{name}_{n}_x']=x
  rows.append(row);print(row,flush=True)
 np.savez_compressed(D/'LIFTED.npz',**arr)
 put(D/'LIFTED.json',dict(rows=rows,executions=exe,source_sha=sha(src),compiler_sha=sha(comp),patches=edits,output_sha=sha(D/'LIFTED.npz'),prior_sha=sha(Y/'REFINED.npz'),scope='frequency quadrature order lift only; angular nodes and support unchanged, not reference continuum'))
if __name__=='__main__':main()
