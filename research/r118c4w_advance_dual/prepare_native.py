"""Generate source-locked native advance probes and primary/secondary work instrumentation."""
from pathlib import Path
D=Path(__file__).resolve().parent;V=D.parent/'r118c4v_material_cone'
s=(V/'probe.inc').read_text()
s=s.replace('let old=map(cp.d.gas_energy_components(&z.gas))?;', 'let old=map(cp.d.gas_energy_components(&z.gas))?;let prim=map(cp.d.general_moments(&z.gas))?.energy;let old_sec=z.cool+z.spec;')
s=s.replace('if balanced {let new=map(cp.d.gas_energy_components(&z.gas))?;z.gas.ledgers.source_u+=(new[0]-old[0])+(new[1]-old[1]);}', '''if balanced {
  let new=map(cp.d.gas_energy_components(&z.gas))?;
  let ds=(z.cool+z.spec)-old_sec;
  let dp=map(cp.d.general_moments(&z.gas))?.energy-prim;
  z.gas.ledgers.source_u+=(new[0]-old[0])+(new[1]-old[1])+dp+ds;
  // Controlled ledger-consistent coordinate perturbation, not physical birth history.
  if tag=="cool"||tag=="dg"{z.gas.ledgers.escaped_u+=ds;}
  if tag=="dg"{z.source_n=cp.grid.moments(&z.dg,g)?.2;}
  if tag=="primary" {
   let count=|v:&DriverState|v.photons.iter().sum::<f64>()+v.photon_inactive_number.iter().sum::<f64>()+v.heii_above.as_ref().map_or(0.,|x|x.number.iter().sum())+v.hei_middle.as_ref().map_or(0.,|x|x.number.iter().sum())+v.hi_below.as_ref().map_or(0.,|x|x.number.iter().sum());
   z.gas.ledgers.source_n+=count(&z.gas)-count(&s.gas);
  }
 }''')
(D/'probe.inc').write_text(s)
s=(V/'native.py').read_text().replace('r118c4v_native_shadow','r118c4w_native_shadow')
a=s.index(' code=');b=s.index(" ch('println!",a)
s=s[:a]+''' code=\'''probe_emit(&mut cp,&s,&g.geometry,"base",0.)?;
 let (s0,old)=prior.ok_or("no prior")?;
 probe_emit(&mut cp,&s0,&old,"old",0.)?;
 \'''+mid+\'''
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
 \'''
'''+s[b:]
# instrument the native bridge work before writing source
a=' p.write_text(s);(D/\'instrumented.rs\').write_text(s)'
assert s.count(a)==1
s=s.replace(a,''' ch('let work=u0-um+um1-u1;', 'let work=u0-um+um1-u1; eprintln!("C4W_DG,{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",self.calls,ga.a,gm.a,gb.a,u0,um,um1,u1,du);')
 ch('cr=cn;cool=uc;spec=us;work+=wc+ws;', 'eprintln!("C4W_SEC,{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",self.calls,ga.a,gm.a,gb.a,c,q,cool,uc,spec,us,wc,ws,work,work+wc+ws);cr=cn;cool=uc;spec=us;work+=wc+ws;')
 p.write_text(s);(D/'instrumented.rs').write_text(s)
 drv=sh/'rust/rei_microphysics/src/axbi_covariant_driver.rs';s=drv.read_text()
 a='pub fn c3p_trial_split';b=s.index(a);c=s.index('pub fn ff_spectral_energy',b);sub=s[b:c]
 for name in ['full','first','fine']:
  key=('let mut ' if name=='fine' else 'let ')+name+'=self.tentative'
  assert sub.count(key)==1;sub=sub.replace(key,'eprintln!("C4W_TRIAL,'+name+'");'+key)
 s=s[:b]+sub+s[c:]
 a='s.ledgers.photon_work += old_u - new_u;'
 assert s.count(a)==1
 s=s.replace(a,\'''let rays0=self.transport.ray_geometry(&g0)?;let rays1=self.transport.ray_geometry(&g1)?;
        let mut stable=0.;let mut cc=0.;
        for (j,r) in rays0.iter().enumerate(){
            for k in j*self.energies.len()..(j+1)*self.energies.len(){
              let e=s.photon_energy_ref[k]+s.photon_inactive_energy_ref[k]+s.heii_above.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hei_middle.as_ref().map_or(0.,|p|p.energy_ref[k])+s.hi_below.as_ref().map_or(0.,|p|p.energy_ref[k]);
              let y=e*(r.scale-rays1[j].scale)-cc;let t=stable+y;cc=(t-stable)-y;stable=t;
            }
        }
        eprintln!("C4W_PRIM,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",s.a,to,old_u,new_u,old_u-new_u,stable);
        s.ledgers.photon_work += old_u - new_u;\''')
 a='s.ledgers.thermal_work += old_w - w_erg_per_h_to_ev(s.gas.w_erg_per_h)?;'
 assert s.count(a)==1;s=s.replace(a,\'''let new_w=w_erg_per_h_to_ev(s.gas.w_erg_per_h)?;
        eprintln!("C4W_THERM,{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",s.a,to,old_w,new_w,old_w-new_w,-old_w*(-2.*(to/s.a).ln()).exp_m1());
        s.ledgers.thermal_work += old_w - new_w;\''')
 drv.write_text(s);(D/'instrumented_driver.rs').write_text(s)
''')
# source primary stable computation should be before moving/partitioning the stock.
s=s.replace("s=s.replace(a,'''let rays0", "s=s.replace(a,'''let rays0")
# Move the stock calculation before move_heii_state/partition_inactive to use same unmodified stock.
s=s.replace('a=\'s.ledgers.photon_work += old_u - new_u;\'','a=\'self.move_heii_state(s,&g1)?;\\n        self.partition_inactive(s, &g1)?;\\n        s.ledgers.photon_work += old_u - new_u;\'')
s=s.replace('s.ledgers.photon_work += old_u - new_u;\'\'\')','self.move_heii_state(s,&g1)?;\\n        self.partition_inactive(s, &g1)?;\\n        s.ledgers.photon_work += old_u - new_u;\'\'\')')
# allow additional runtime for all probes
s=s.replace('timeout=480','timeout=850').replace("instrumented_sha=sha(D/'instrumented.rs'),","instrumented_sha=sha(D/'instrumented.rs'),driver_sha=sha(D/'instrumented_driver.rs'),")
(D/'native.py').write_text(s)
