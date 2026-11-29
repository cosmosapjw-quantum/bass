"""Retry cooling/DG coordinates with source-native cumulative cooling/CMB ledger consistency."""
from pathlib import Path
import numpy as np,hashlib,json,gzip,os,subprocess as sp,time
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';H=Path.home()/'r118c4w_native_shadow';K=E.parent/'r118c4m_coupled_stage'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 b=json.loads((D/'BUILD.json').read_text());exe=H/'bridge/target/release/c3x_dg_bridge';assert sha(exe)==b['binary_sha'];z=D/'NATIVE_BINARY.gz';z.write_bytes(gzip.compress(exe.read_bytes(),mtime=0))
 src=H/'bridge/src/main.rs';s=src.read_text();assert sha(src)==b['instrumented_sha']
 old='if tag=="cool"||tag=="dg"{z.gas.ledgers.escaped_u+=ds;}'
 new='''if tag=="cool"{
   z.gas.ledgers.escaped_u+=ds;
   let k=(0..7).max_by(|&i,&j|z.gas.cooling_ev[i].total_cmp(&z.gas.cooling_ev[j])).unwrap();
   z.gas.cooling_ev[k]+=ds;
  }
  if tag=="dg"{z.gas.ledgers.cmb_input-=ds;}'''
 assert s.count(old)==1;s=s.replace(old,new)
 old='for tag in ["H","HeII","thermal","primary","cool","dg"]';assert s.count(old)==1;s=s.replace(old,'for tag in ["cool","dg"]')
 src.write_text(s);(D/'retry_instrumented.rs').write_text(s)
 env=os.environ.copy();env.update(CARGO_BUILD_JOBS='3',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',C4N_CAPTURE='1',R118C4M_TRACE='1');cmd=b['build_cmd']
 with (D/'RETRY_BUILD.log').open('w') as f:r=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=240)
 assert r.returncode==0
 zz=D/'RETRY_BINARY.gz';zz.write_bytes(gzip.compress(exe.read_bytes(),mtime=0));out=H/'run_retry';cmd2=b['run_cmd'].copy();cmd2[2]=str(out);t0=time.monotonic()
 with (D/'RETRY_NATIVE.log').open('w') as f:r=sp.run(cmd2,env=env,stdout=f,stderr=sp.STDOUT,timeout=420)
 parity={f:sha(out/f)==sha(E/('base_'+f)) for f in ['history.csv','matter.csv','stock.csv','external.csv','RETURN.txt'] if (out/f).exists()}
 (D/'RETRY_BUILD.json').write_text(json.dumps(dict(initial_build_sha=sha(D/'BUILD.json'),instrumented_sha=sha(src),binary_sha=sha(exe),binary_gzip_sha=sha(zz),cmd=cmd2,exit=r.returncode,seconds=time.monotonic()-t0,parity=parity),indent=2)+'\n')
 assert r.returncode==0 and len(parity)==5 and all(parity.values())
 print('RETRY_COMPLETE',parity,flush=True)
if __name__=='__main__':main()
