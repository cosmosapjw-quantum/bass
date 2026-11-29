"""Isolated actual native paired substep stock capture; exact VigilODE directed module."""
from pathlib import Path
import hashlib,tarfile,json,subprocess as sp,os,time,gzip
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';W=D.parent/'r118c4w_advance_dual';F=E.parent/'r118c4f_external_stress';V=Path.home()/'worktrees/vigilode-vr0-mission-reset-20261129';H=Path.home()/'r118c4x_native_shadow'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 head=sp.check_output(['git','-C',str(V),'rev-parse','HEAD'],text=True).strip();assert head=='ea7b910f86226bea2b09e2e8713d110590f9a6c6'
 bid=json.loads((E/'BUILD_ID.json').read_text());arc=F/'NATIVE_SHADOW_SOURCE.tar.gz';assert sha(arc)==bid['prior_archive'];assert not H.exists();H.mkdir()
 with tarfile.open(arc) as t:
  for m in t.getmembers():
   assert m.isfile() and not m.name.startswith('/') and '..' not in Path(m.name).parts
   p=H/m.name;p.parent.mkdir(parents=True,exist_ok=True);p.write_bytes(t.extractfile(m).read())
 for f,v in bid['changes'].items():
  src=E/v['file'];assert sha(src)==v['sha'];dst=H/f;dst.parent.mkdir(parents=True,exist_ok=True);dst.write_bytes(src.read_bytes())
 prior=json.loads((W/'RETRY_BUILD.json').read_text());assert sha(W/'retry_instrumented.rs')==prior['instrumented_sha']
 s=(W/'retry_instrumented.rs').read_text()
 def ch(a,b):
  nonlocal s
  assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
 ch('struct Coupler{','struct Coupler{pair_trace:Vec<State>,')
 ch('let mut cp=Coupler{','let mut cp=Coupler{pair_trace:Vec::new(),')
 ch('self.calls+=1;map(self.d.set_general_interval','self.pair_trace.clear();self.calls+=1;map(self.d.set_general_interval')
 ch('cr=cn;cool=uc;spec=us;work+=wc+ws;sn+=dn;tau+=depth;','cr=cn;cool=uc;spec=us;work+=wc+ws;sn+=dn;tau+=depth;self.pair_trace.push(State{gas:b.clone(),cool,spec,work,cr:cr.clone(),dg:dg.clone(),source_n:sn,diag,edge,err,tau});')
 ch('fn main()->Result<(),Box<dyn std::error::Error>>{',(D/'pair.inc').read_text()+'\nfn main()->Result<(),Box<dyn std::error::Error>>{')
 i=s.index(' for tag in ["cool","dg"]');j=s.index(' println!("COMPLETE bins=',i)
 s=s[:i]+''' for tag in ["H","HeII","thermal","primary","cool","dg"]{
  for ep in [0.003,0.001]{
   let zp=perturb(&mut cp,&s0,&old,tag,ep,true)?;
   let zm=perturb(&mut cp,&s0,&old,tag,-ep,true)?;
   pair_emit(&mut cp,&zp,&zm,&old,tag,ep,0)?;
   let ap=cp.advance(&zp,&old,&mid,&g.geometry)?;let tp=cp.pair_trace.clone();
   let am=cp.advance(&zm,&old,&mid,&g.geometry)?;let tm=cp.pair_trace.clone();
   assert_eq!(tp.len(),2);assert_eq!(tm.len(),2);
   let gm=cp.geom_at(&old,tp[0].gas.a)?;
   pair_emit(&mut cp,&tp[0],&tm[0],&gm,tag,ep,1)?;
   pair_emit(&mut cp,&ap,&am,&g.geometry,tag,ep,2)?;
  }
 }
 '''+s[j:]
 drv=W/'instrumented_driver.rs';assert sha(drv)==json.loads((W/'BUILD.json').read_text())['driver_sha'];(H/'rust/rei_microphysics/src/axbi_covariant_driver.rs').write_bytes(drv.read_bytes())
 p=H/'bridge/src/main.rs';p.write_text(s);(D/'instrumented.rs').write_text(s)
 f=V/'crates/rodas5p-core/src/directed.rs';raw=sp.check_output(['git','-C',str(V),'show','HEAD:crates/rodas5p-core/src/directed.rs']);assert raw==f.read_bytes();(D/'directed.rs').write_bytes(raw);(H/'bridge/src/directed.rs').write_bytes(raw);(D/'VIGILODE_LICENSE.txt').write_bytes((V/'LICENSE').read_bytes())
 env=os.environ.copy();env.update(CARGO_BUILD_JOBS='3',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',C4N_CAPTURE='1',R118C4M_TRACE='1');cmd=['cargo','build','--offline','--release','--manifest-path',str(H/'bridge/Cargo.toml'),'--bin','c3x_dg_bridge']
 with (D/'BUILD.log').open('w') as f:rc=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=420).returncode
 assert rc==0,rc
 exe=H/'bridge/target/release/c3x_dg_bridge';out=H/'run';cfg=E.parent/'r118c4m_coupled_stage/base.cfg';cmd2=[str(exe),str(cfg),str(out),'1024','129','4','4','19.99995','on','fine','mean','0','0'];st=time.monotonic()
 with (D/'NATIVE.log').open('w') as f:rc=sp.run(cmd2,env=env,stdout=f,stderr=sp.STDOUT,timeout=600).returncode
 parity={f:sha(out/f)==sha(E/('base_'+f)) for f in ['history.csv','matter.csv','stock.csv','external.csv','RETURN.txt'] if (out/f).exists()}
 z=D/'NATIVE_BINARY.gz';z.write_bytes(gzip.compress(exe.read_bytes(),mtime=0));data=dict(vigilode_commit=head,directed_sha=sha(D/'directed.rs'),archive_sha=sha(arc),prior_sha=sha(W/'retry_instrumented.rs'),driver_sha=sha(drv),instrumented_sha=sha(D/'instrumented.rs'),binary_sha=sha(exe),exit=rc,seconds=time.monotonic()-st,parity=parity,cmd=cmd2,build=cmd)
 (D/'BUILD.json').write_text(json.dumps(data,indent=2)+'\n');assert rc==0 and len(parity)==5 and all(parity.values()),data
 print('NATIVE_COMPLETE',parity,flush=True)
if __name__=='__main__':main()
