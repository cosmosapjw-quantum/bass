// Research-only local coordinate probes on actual accepted native state.
fn probe_emit(cp:&mut Coupler,s:&State,g:&OwnedState,tag:&str,p:f64)->Result<(),String>{
 let m=map(cp.d.general_moments(&s.gas))?;let[w,b]=map(cp.d.gas_energy_components(&s.gas))?;
 let v=cp.contribution(s,g)?;let led=cp.ledger(s)?;let l=&s.gas.ledgers;
 let work=l.thermal_work+l.photon_work+l.boundary_u+s.work;
 let mut vals=vec![g.a,m.energy,w,b,s.cool,s.spec,l.source_u,work,led,v.rho,v.ne_m3,v.photon_rho];
 for (i,j) in [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]{vals.push(v.pressure[i][j]);}
 for x in s.gas.gas.fractions{vals.push(x);}
 print!("PROBE,{tag},{p:.17e}");for x in vals{print!(",{x:.17e}");}println!();Ok(())
}
fn perturb(cp:&mut Coupler,s:&State,g:&OwnedState,tag:&str,p:f64,balanced:bool)->Result<State,String>{
 let mut z=s.clone();let old=map(cp.d.gas_energy_components(&z.gas))?;let prim=map(cp.d.general_moments(&z.gas))?.energy;let old_sec=z.cool+z.spec;
 match tag {
  "H"=>z.gas.gas.fractions[0]*=1.+p,
  "HeII"=>z.gas.gas.fractions[1]*=1.+p,
  "thermal"=>z.gas.gas.w_erg_per_h*=1.+p,
  "primary"=>{
   for x in &mut z.gas.photons{*x*=1.+p;}for x in &mut z.gas.photon_energy_ref{*x*=1.+p;}
   for x in &mut z.gas.photon_inactive_number{*x*=1.+p;}for x in &mut z.gas.photon_inactive_energy_ref{*x*=1.+p;}
   for x in [&mut z.gas.heii_above,&mut z.gas.hei_middle,&mut z.gas.hi_below]{if let Some(v)=x {for n in &mut v.number{*n*=1.+p;}for e in &mut v.energy_ref{*e*=1.+p;}}}
  },
  "cool"=>{for x in &mut z.cr{*x*=1.+p;}z.cool=cp.rays.moments(&z.cr,g)?.0;},
  "dg"=>{for arr in [&mut z.dg.n,&mut z.dg.v,&mut z.dg.dn,&mut z.dg.dv]{for x in arr{*x*=1.+p;}}z.spec=cp.grid.moments(&z.dg,g)?.0;},
  "source"=>z.gas.ledgers.source_u*=1.+p,
  "work"=>z.work+=p*1.0e-10,
  _=>return Err("unknown probe".into())
 }
 if balanced {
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
 }
 Ok(z)
}
