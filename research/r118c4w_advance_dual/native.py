"""Build an isolated, SHA-locked native REI/BASS shadow and source-owned probe."""
from pathlib import Path
import hashlib,tarfile,json,subprocess as sp,tempfile,os,time,numpy as np
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';F=E.parent/'r118c4f_external_stress';K=E.parent/'r118c4m_coupled_stage'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 bid=json.loads((E/'BUILD_ID.json').read_text());arc=F/'NATIVE_SHADOW_SOURCE.tar.gz';assert sha(arc)==bid['prior_archive']
 sh=Path.home()/'r118c4w_native_shadow';assert not sh.exists();sh.mkdir()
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
 let (s0,old)=prior.ok_or("no prior")?;
 probe_emit(&mut cp,&s0,&old,"old",0.)?;
 '''+mid+'''
 let z=cp.advance(&s0,&old,&mid,&g.geometry)?;
 probe_emit(&mut cp,&z,&g.geometry,"advance_base",0.)?;
 for tag in ["H","HeII","thermal","primary","cool","dg"]{
  for ep in [0.003,-0.003,0.001,-0.001]{
   match perturb(&mut cp,&s0,&old,tag,ep,true){
    Ok(z)=>{
     probe_emit(&mut cp,&z,&old,&format!("before_{tag}"),ep)?;
     match cp.advance(&z,&old,&mid,&g.geometry){
      Ok(z)=>{probe_emit(&mut cp,&z,&g.geometry,&format!("advance_{tag}"),ep)?;},
      Err(e)=>println!("ADVANCE_ERROR,{tag},{ep},{e}")
     }
    },
    Err(e)=>println!("PROBE_ERROR,{tag},{ep},{e}")
   }
  }
 }
 '''
 ch('println!("COMPLETE bins=',code+'\n println!("COMPLETE bins=')
 ch('let work=u0-um+um1-u1;', 'let work=u0-um+um1-u1; eprintln!("C4W_DG,{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",self.calls,ga.a,gm.a,gb.a,u0,um,um1,u1,du);')
 ch('cr=cn;cool=uc;spec=us;work+=wc+ws;', 'eprintln!("C4W_SEC,{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",self.calls,ga.a,gm.a,gb.a,c,q,cool,uc,spec,us,wc,ws,work,work+wc+ws);cr=cn;cool=uc;spec=us;work+=wc+ws;')
 p.write_text(s);(D/'instrumented.rs').write_text(s)
 drv=sh/'rust/rei_microphysics/src/axbi_covariant_driver.rs';s=drv.read_text()
 a='pub fn c3p_trial_split';b=s.index(a);c=s.index('pub fn ff_spectral_energy',b);sub=s[b:c]
 for name in ['full','first','fine']:
  key=('let mut ' if name=='fine' else 'let ')+name+'=self.tentative'
  assert sub.count(key)==1;sub=sub.replace(key,'eprintln!("C4W_TRIAL,'+name+'");'+key)
 s=s[:b]+sub+s[c:]
 a='self.move_heii_state(s,&g1)?;\n        self.partition_inactive(s, &g1)?;\n        s.ledgers.photon_work += old_u - new_u;'
 assert s.count(a)==1
 s=s.replace(a,'''let rays0=self.transport.ray_geometry(&g0)?;let rays1=self.transport.ray_geometry(&g1)?;
        let mut stable=0.;let mut cc=0.;
        for (j,r) in rays0.iter().enumerate(){
            for k in j*self.energies.len()..(j+1)*self.energies.len(){
              let e=s.photon_energy_ref[k]+s.photon_inactive_energy_ref[k]+s.heii_above.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hei_middle.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hi_below.as_ref().map_or(0.,|p|p.energy_ref[k]);
              let y=e*(r.scale-rays1[j].scale)-cc;let t=stable+y;cc=(t-stable)-y;stable=t;
            }
        }
        eprintln!("C4W_PRIM,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",s.a,to,old_u,new_u,old_u-new_u,stable);
        self.move_heii_state(s,&g1)?;\n        self.partition_inactive(s, &g1)?;\n        s.ledgers.photon_work += old_u - new_u;''')
 a='s.ledgers.thermal_work += old_w - w_erg_per_h_to_ev(s.gas.w_erg_per_h)?;'
 assert s.count(a)==1;s=s.replace(a,'''let new_w=w_erg_per_h_to_ev(s.gas.w_erg_per_h)?;
        eprintln!("C4W_THERM,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",s.a,to,old_w,new_w,old_w-new_w,-old_w*(-2.*(to/s.a).ln()).exp_m1());
        s.ledgers.thermal_work += old_w - new_w;''')
 drv.write_text(s);(D/'instrumented_driver.rs').write_text(s)

 env=os.environ.copy();env.update(CARGO_BUILD_JOBS='3',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
 cmd=['cargo','build','--offline','--release','--manifest-path',str(sh/'bridge/Cargo.toml'),'--bin','c3x_dg_bridge']
 with (D/'BUILD.log').open('w') as f:r=sp.run(cmd,env=env,stdout=f,stderr=sp.STDOUT,timeout=420)
 assert r.returncode==0
 exe=sh/'bridge/target/release/c3x_dg_bridge';cfg=K/'base.cfg';out=sh/'run';env.update(C4N_CAPTURE='1',R118C4M_TRACE='1');cmd2=[str(exe),str(cfg),str(out),'1024','129','4','4','19.99995','on','fine','mean','0','0'];st=time.monotonic()
 with (D/'NATIVE.log').open('w') as f:r=sp.run(cmd2,env=env,stdout=f,stderr=sp.STDOUT,timeout=850)
 parity={f:sha(out/f)==sha(E/('base_'+f)) for f in ['history.csv','matter.csv','stock.csv','external.csv','RETURN.txt'] if (out/f).exists()}
 (D/'BUILD.json').write_text(json.dumps(dict(archive_sha=sha(arc),prior_build_sha=sha(E/'BUILD_ID.json'),instrumented_sha=sha(D/'instrumented.rs'),driver_sha=sha(D/'instrumented_driver.rs'),binary_sha=sha(exe),cfg_sha=sha(cfg),build_cmd=cmd,run_cmd=cmd2,exit=r.returncode,seconds=time.monotonic()-st,parity=parity,shadow=str(sh)),indent=2)+'\n')
 assert r.returncode==0 and len(parity)==5 and all(parity.values()),(r.returncode,parity)
 print('NATIVE_COMPLETE',parity,flush=True)
if __name__=='__main__':main()
