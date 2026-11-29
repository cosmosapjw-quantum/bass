"""Run archived actual REI/BASS coupled owner in an initial-shear direction."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,subprocess as sp,tempfile,os,time,concurrent.futures as cf
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';K=E.parent/'r118c4m_coupled_stage'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 bid=json.loads((E/'BUILD_ID.json').read_text());raw=gzip.decompress((E/'c3x_dg_bridge.gz').read_bytes());assert hashlib.sha256(raw).hexdigest()==bid['bins']['c3x_dg_bridge']
 cfg=K/'base.cfg';runs=[];arr={}
 with tempfile.TemporaryDirectory(prefix='c4u_bridge_') as tmp:
  exe=Path(tmp)/'bridge';exe.write_bytes(raw);exe.chmod(0o700)
  def run(p):
   tag=f'shear{p:+g}';out=Path(tmp)/tag;env=os.environ.copy();env.update(C4M_SHEAR_SCALE=str(1+p),C4N_CAPTURE='1',R118C4M_TRACE='1',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
   cmd=[str(exe),str(cfg),str(out),'1024','129','4','4','19.99995','on','fine','mean','0','0'];st=time.monotonic()
   with (D/(tag+'.log')).open('w') as f:r=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=420)
   print(tag,r.returncode,time.monotonic()-st,flush=True)
   meta=dict(tag=tag,p=p,exit=r.returncode,seconds=time.monotonic()-st,config_sha=sha(cfg),binary_sha=bid['bins']['c3x_dg_bridge'],cmd=cmd,files={})
   if r.returncode!=0:return meta
   for f in sorted(out.iterdir()):
    if f.is_file():
     o=D/(tag+'_'+f.name);o.write_bytes(f.read_bytes());meta['files'][o.name]=sha(o)
   ls=(D/(tag+'.log')).read_text().splitlines();a=np.array([list(map(float,l.split(',')[1:])) for l in ls if l.startswith('C4N_EXT,')]);g=np.array([list(map(float,l.split(',')[1:])) for l in ls if l.startswith('C4M_GEOM,')]).reshape(4,3,27)
   assert len(set(a[:,0]))==9 and a.shape[1]==12
   tab=[]
   for j in range(9):
    v=a[a[:,0]==j,1:];assert len(v)>0 and np.array_equal(v,np.broadcast_to(v[0],v.shape));tab.append(v[0])
   tab=np.array(tab);assert np.array_equal(tab[:,0],np.r_[g[0,0,2],g[:,1:,2].ravel()])
   dd=np.zeros((9,11));dd[:,:2]=tab[:,:2];dd[:,2:10]=tab[:,3:];dd[::2][:4,10]=g[:,0,1]
   np.savetxt(D/(tag+'_stage.csv'),dd,delimiter=',',fmt='%.17e');np.savez_compressed(D/(tag+'_geom.npz'),geom=g,work=tab[:,[0,1,2]],table=dd)
   for suffix in ['_stage.csv','_geom.npz','.log']:meta['files'][tag+suffix]=sha(D/(tag+suffix))
   if p==0:
    meta['prior_exact']={f:(D/(tag+'_'+f)).read_bytes()==(E/('base_'+f)).read_bytes() for f in ['history.csv','matter.csv','stock.csv','external.csv','RETURN.txt']}
   return meta
  with cf.ThreadPoolExecutor(2) as ex:runs=list(ex.map(run,[0.,-.01,.01,-.003,.003]))
 (D/'CAPTURE.json').write_text(json.dumps(dict(runs=runs,source_sha=sha(E/'instrumented_bridge.rs'),build_sha=sha(E/'BUILD_ID.json'),scope='actual archived coupled bridge; initial shear scale direction, same source config, native chemistry and DG coupling, no full stage partial Jacobian'),indent=2,allow_nan=False)+'\n')
 assert all(r['exit']==0 for r in runs) and all(runs[0]['prior_exact'].values())
 print('CAPTURE_COMPLETE',[(r['tag'],r['seconds']) for r in runs],flush=True)
if __name__=='__main__':main()
