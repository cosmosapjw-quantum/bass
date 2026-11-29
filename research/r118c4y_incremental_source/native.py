"""Source-locked isolated native stage and DG birth-work research."""
from pathlib import Path
import hashlib,tarfile,json,subprocess as sp,os,time,gzip
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';W=D.parent/'r118c4w_advance_dual';X=D.parent/'r118c4x_paired_ledger';F=E.parent/'r118c4f_external_stress';H=Path.home()/'r118c4y_native_shadow'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 bid=json.loads((E/'BUILD_ID.json').read_text());arc=F/'NATIVE_SHADOW_SOURCE.tar.gz';assert sha(arc)==bid['prior_archive'];assert H.name=='r118c4y_native_shadow' and not H.is_symlink();H.mkdir(exist_ok=True)
 with tarfile.open(arc) as t:
  for m in t.getmembers():
   assert m.isfile() and not m.name.startswith('/') and '..' not in Path(m.name).parts
   p=H/m.name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(t.extractfile(m).read())
 for f,v in bid['changes'].items():
  src=E/v['file'];assert sha(src)==v['sha'];dst=H/f;dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(src.read_bytes())
 b=json.loads((X/'BUILD.json').read_text());assert sha(X/'instrumented.rs')==b['instrumented_sha'];assert sha(W/'instrumented_driver.rs')==b['driver_sha']
 s=(X/'instrumented.rs').read_text()
 def ch(a,b):
  nonlocal s
  assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
 ch('let u0=self.grid.moments(stock,ga)?.0;let um=self.grid.moments(stock,gm)?.0;','let u0=self.grid.moments(stock,ga)?.0;let um=self.grid.moments(stock,gm)?.0;let wpre=self.grid.c4y_work(stock,ga,gm,self.calls,0)?;')
 ch('let um1=self.grid.moments(stock,gm)?.0;let u1=self.grid.moments(stock,gb)?.0;let work=u0-um+um1-u1;', 'let um1=self.grid.moments(stock,gm)?.0;let u1=self.grid.moments(stock,gb)?.0;let work=u0-um+um1-u1;let wpost=self.grid.c4y_work(stock,gm,gb,self.calls,1)?;eprintln!("C4Y_WORK_SUM,{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",self.calls,ga.a,gb.a,work,wpre,wpost);')
 i=s.index(' for tag in ["H","HeII","thermal","primary","cool","dg"]');j=s.index(' println!("COMPLETE bins=',i)
 s=s[:i]+''' for ep in [0.001,-0.001] {
  let z=perturb(&mut cp,&s0,&old,"H",ep,true)?;
  eprintln!("C4Y_PAIR_START,{ep:.17e}");
  let z=cp.advance(&z,&old,&mid,&g.geometry)?;
  probe_emit(&mut cp,&z,&g.geometry,"H_pair",ep)?;
 }
 '''+s[j:]
 drv=(W/'instrumented_driver.rs').read_text();a='                let mut c4i_local_jac:Option<[[f64;4];4]>=None;';assert drv.count(a)==1;drv=drv.replace(a,(D/'increment.inc').read_text()+a)
 dd=H/'rust/rei_microphysics/src/axbi_covariant_driver.rs';dd.write_text(drv);(D/'instrumented_driver.rs').write_text(drv)
 grid=H/'bridge/src/dg.rs';g=grid.read_text();a=' pub fn coefficients(&self,s:&Stock)';assert g.count(a)==1;g=g.replace(a,(D/'work.inc').read_text()+a);grid.write_text(g);(D/'instrumented_dg.rs').write_text(g)
 p=H/'bridge/src/main.rs';p.write_text(s);(D/'instrumented.rs').write_text(s)
 f=X/'directed.rs';assert sha(f)==b['directed_sha'];(D/'directed.rs').write_bytes(f.read_bytes());(H/'bridge/src/directed.rs').write_bytes(f.read_bytes());(D/'VIGILODE_LICENSE.txt').write_bytes((X/'VIGILODE_LICENSE.txt').read_bytes())
 env=os.environ.copy();env.update(CARGO_BUILD_JOBS='3',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',C4N_CAPTURE='1',R118C4M_TRACE='1');cmd=['cargo','build','--offline','--release','--manifest-path',str(H/'bridge/Cargo.toml'),'--bin','c3x_dg_bridge']
 with (D/'BUILD.log').open('w') as f:rc=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=420).returncode
 assert rc==0,rc
 exe=H/'bridge/target/release/c3x_dg_bridge';out=H/'run';cfg=E.parent/'r118c4m_coupled_stage/base.cfg';cmd2=[str(exe),str(cfg),str(out),'1024','129','4','4','19.99995','on','fine','mean','0','0'];st=time.monotonic()
 with (D/'NATIVE.log').open('w') as f:rc=sp.run(cmd2,env=env,stdout=f,stderr=sp.STDOUT,timeout=480).returncode
 parity={f:sha(out/f)==sha(E/('base_'+f)) for f in ['history.csv','matter.csv','stock.csv','external.csv','RETURN.txt'] if (out/f).exists()}
 (D/'NATIVE_BINARY.gz').write_bytes(gzip.compress(exe.read_bytes(),mtime=0));data=dict(archive_sha=sha(arc),prior_build_sha=sha(X/'BUILD.json'),sources={f:sha(D/f) for f in ['instrumented.rs','instrumented_driver.rs','instrumented_dg.rs','directed.rs']},binary_sha=sha(exe),exit=rc,seconds=time.monotonic()-st,parity=parity,cmd=cmd2,build=cmd)
 (D/'BUILD.json').write_text(json.dumps(data,indent=2)+'\n');assert rc==0 and len(parity)==5 and all(parity.values()),data
 print('NATIVE_COMPLETE',parity,flush=True)
if __name__=='__main__':main()
