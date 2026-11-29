"""Build an isolated, SHA-locked native REI/BASS shadow and source-owned probe."""
from pathlib import Path
import hashlib,tarfile,json,subprocess as sp,tempfile,os,time,numpy as np
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';F=E.parent/'r118c4f_external_stress';K=E.parent/'r118c4m_coupled_stage'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 bid=json.loads((E/'BUILD_ID.json').read_text());arc=F/'NATIVE_SHADOW_SOURCE.tar.gz';assert sha(arc)==bid['prior_archive']
 sh=Path.home()/'r118c4v_native_shadow';assert not sh.exists();sh.mkdir()
 with tarfile.open(arc) as t:
  for m in t.getmembers():
   assert m.isfile() and not m.name.startswith('/') and '..' not in Path(m.name).parts
   p=sh/m.name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(t.extractfile(m).read())
 for f,v in bid['changes'].items():
  src=E/v['file'];assert sha(src)==v['sha'];dst=sh/f;dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(src.read_bytes())
 p=sh/'bridge/src/main.rs';s=p.read_text();probe=(D/'probe.inc').read_text()
 def ch(a,b):
  nonlocal s
  assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
 ch('fn main()->Result<(),Box<dyn std::error::Error>>{',probe+'\nfn main()->Result<(),Box<dyn std::error::Error>>{')
 ch('let a0=g.geometry.a;let mut tau=0.;','let mut prior=None;let a0=g.geometry.a;let mut tau=0.;')
 ch('if i==ns{break}', 'if i+1==ns{prior=Some((s.clone(),g.geometry.clone()));}\n  if i==ns{break}')
 a=np.array([list(map(float,l.split(',')[1:])) for l in (E/'base.log').read_text().splitlines() if l.startswith('C4M_GEOM,')]).reshape(4,3,27)[-1,1]
 arr=lambda v:'['+','.join(format(x,'.17e') for x in v)+']'
 mid='let mut mid=old.clone();mid.a='+format(a[2],'.17e')+';mid.h='+format(a[3],'.17e')+';mid.s='+arr(a[4:9])+';let ff='+arr(a[9:18])+';for i in 0..3{for j in 0..3{mid.f[(i,j)]=ff[3*i+j];}}'
 code='''probe_emit(&mut cp,&s,&g.geometry,"base",0.)?;
 for tag in ["H","HeII","thermal","primary","cool","dg","source","work"]{
  for ep in [0.003,-0.003,0.001,-0.001]{
   match perturb(&mut cp,&s,&g.geometry,tag,ep,false).and_then(|z|probe_emit(&mut cp,&z,&g.geometry,tag,ep)){
    Ok(())=>(),Err(e)=>println!("PROBE_ERROR,{tag},{ep},{e}")
   }
  }
 }
 let (s0,old)=prior.ok_or("no prior")?;
 '''+mid+'''
 // Full last accepted interval has the exact captured midpoint and end.
 for (tag,ep) in [("base",0.),("H",0.001),("H",-0.001),("thermal",0.001),("thermal",-0.001)]{
  let z=if tag=="base"{s0.clone()}else{perturb(&mut cp,&s0,&old,tag,ep,true)?};
  match cp.advance(&z,&old,&mid,&g.geometry){
   Ok(z)=>{probe_emit(&mut cp,&z,&g.geometry,&format!("advance_{tag}"),ep)?;},
   Err(e)=>println!("ADVANCE_ERROR,{tag},{ep},{e}"),
  }
 }
 '''
 ch('println!("COMPLETE bins=',code+'\n println!("COMPLETE bins=')
 p.write_text(s);(D/'instrumented.rs').write_text(s)
 env=os.environ.copy();env.update(CARGO_BUILD_JOBS='3',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
 cmd=['cargo','build','--offline','--release','--manifest-path',str(sh/'bridge/Cargo.toml'),'--bin','c3x_dg_bridge']
 with (D/'BUILD.log').open('w') as f:r=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=420)
 assert r.returncode==0
 exe=sh/'bridge/target/release/c3x_dg_bridge';cfg=K/'base.cfg';out=sh/'run';env.update(C4N_CAPTURE='1',R118C4M_TRACE='1');cmd2=[str(exe),str(cfg),str(out),'1024','129','4','4','19.99995','on','fine','mean','0','0'];st=time.monotonic()
 with (D/'NATIVE.log').open('w') as f:r=sp.run(cmd2,env=env,stdout=f,stderr=sp.STDOUT,timeout=480)
 parity={f:sha(out/f)==sha(E/('base_'+f)) for f in ['history.csv','matter.csv','stock.csv','external.csv','RETURN.txt'] if (out/f).exists()}
 (D/'BUILD.json').write_text(json.dumps(dict(archive_sha=sha(arc),prior_build_sha=sha(E/'BUILD_ID.json'),instrumented_sha=sha(D/'instrumented.rs'),binary_sha=sha(exe),cfg_sha=sha(cfg),build_cmd=cmd,run_cmd=cmd2,exit=r.returncode,seconds=time.monotonic()-st,parity=parity,shadow=str(sh)),indent=2)+'\n')
 assert r.returncode==0 and len(parity)==5 and all(parity.values()),(r.returncode,parity)
 print('NATIVE_COMPLETE',parity,flush=True)
if __name__=='__main__':main()
