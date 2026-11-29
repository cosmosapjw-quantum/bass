"""Bounded source-native Newton residual target sensitivity, no production changes."""
from pathlib import Path
import subprocess as sp,os,json,hashlib,gzip,time
D=Path(__file__).resolve().parent;H=Path.home()/'r118c4x_native_shadow';E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';W=D.parent/'r118c4w_advance_dual'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 b=json.loads((D/'BUILD.json').read_text());drv=H/'rust/rei_microphysics/src/axbi_covariant_driver.rs';assert sha(drv)==b['driver_sha'];s=drv.read_text()
 a='    fn chemical_stage_impl(&self,s:&mut DriverState,dt:f64,counter:&mut usize,birth:Option<StageStocks>,budget:Option<f64>)->Result<(),ForwardError>{'
 assert s.count(a)==1
 s='static C4X_NEWTON_TARGET:std::sync::atomic::AtomicU64=std::sync::atomic::AtomicU64::new(1e-11_f64.to_bits());\n'+s if not s.startswith('//!') else s.replace(a,'    pub fn c4x_set_newton_target(&self,t:f64){assert!(t>0. && t.is_finite());C4X_NEWTON_TARGET.store(t.to_bits(),std::sync::atomic::Ordering::Relaxed);}\n'+a+'\n        let c4x_target=f64::from_bits(C4X_NEWTON_TARGET.load(std::sync::atomic::Ordering::Relaxed));')
 # Put module static after initial doc comments (inner documentation preserved).
 if not 'let c4x_target=' in s:raise AssertionError('unexpected driver header')
 i=s.index('impl Driver{') if 'impl Driver{' in s else s.index('impl Driver {')
 s=s[:i]+'static C4X_NEWTON_TARGET:std::sync::atomic::AtomicU64=std::sync::atomic::AtomicU64::new(1e-11_f64.to_bits());\n'+s[i:]
 assert s.count('norm/1e-11')==1 and s.count('if budget.is_some(){1.}else{1e-11}')==1
 s=s.replace('norm/1e-11','norm/c4x_target').replace('if budget.is_some(){1.}else{1e-11}','if budget.is_some(){1.}else{c4x_target}')
 a='if score <= if budget.is_some(){1.}else{c4x_target} {'
 s=s.replace(a,a+'\n                if c4x_target<1e-11 {eprintln!("C4X_CHEM_TARGET,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",c4x_target,old.a,norm,score,if budget.is_some(){defect(x,&stocks,&rhs)?}else{0.});}')
 drv.write_text(s);(D/'tight_driver.rs').write_text(s)
 p=H/'bridge/src/main.rs';assert sha(p)==b['instrumented_sha'];s=p.read_text();i=s.index(' for tag in ["H","HeII","thermal","primary","cool","dg"]');j=s.index(' println!("COMPLETE bins=',i)
 s=s[:i]+''' for tol in [1e-14,1e-16]{
  cp.d.c4x_set_newton_target(tol);
  for tag in ["H","HeII"]{
   for ep in [0.003,0.001]{
    let lab=format!("{tag}_tol{tol:e}");
    let zp=perturb(&mut cp,&s0,&old,tag,ep,true)?;let zm=perturb(&mut cp,&s0,&old,tag,-ep,true)?;
    pair_emit(&mut cp,&zp,&zm,&old,&lab,ep,0)?;
    let ap=cp.advance(&zp,&old,&mid,&g.geometry);let tp=cp.pair_trace.clone();
    let am=cp.advance(&zm,&old,&mid,&g.geometry);let tm=cp.pair_trace.clone();
    match (ap,am){
     (Ok(ap),Ok(am))=>{
      assert_eq!(tp.len(),2);assert_eq!(tm.len(),2);let gm=cp.geom_at(&old,tp[0].gas.a)?;
      pair_emit(&mut cp,&tp[0],&tm[0],&gm,&lab,ep,1)?;pair_emit(&mut cp,&ap,&am,&g.geometry,&lab,ep,2)?;
     },
     (p,m)=>println!("TIGHT_REFUSED,{lab},{ep},{:?},{:?}",p.err(),m.err())
    }
   }
  }
 }
 '''+s[j:]
 p.write_text(s);(D/'tight_instrumented.rs').write_text(s)
 env=os.environ.copy();env.update(CARGO_BUILD_JOBS='3',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',C4N_CAPTURE='1',R118C4M_TRACE='1')
 cmd=b['build']
 with (D/'TIGHT_BUILD.log').open('w') as f:rc=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=240).returncode
 assert rc==0,rc
 exe=H/'bridge/target/release/c3x_dg_bridge';out=H/'run_tight';cmd2=b['cmd'].copy();cmd2[2]=str(out);st=time.monotonic()
 with (D/'TIGHT_NATIVE.log').open('w') as f:rc=sp.run(cmd2,env=env,stdout=f,stderr=sp.STDOUT,timeout=420).returncode
 z=D/'TIGHT_BINARY.gz';z.write_bytes(gzip.compress(exe.read_bytes(),mtime=0));parity={f:sha(out/f)==sha(E/('base_'+f)) for f in ['history.csv','matter.csv','stock.csv','external.csv','RETURN.txt'] if (out/f).exists()}
 m=dict(original_build_sha=sha(D/'BUILD.json'),driver_sha=sha(drv),instrumented_sha=sha(p),binary_sha=sha(exe),exit=rc,seconds=time.monotonic()-st,parity=parity,cmd=cmd2)
 (D/'TIGHT_BUILD.json').write_text(json.dumps(m,indent=2)+'\n');assert rc==0 and len(parity)==5 and all(parity.values()),m
 print('TIGHT_COMPLETE',parity,flush=True)
if __name__=='__main__':main()
