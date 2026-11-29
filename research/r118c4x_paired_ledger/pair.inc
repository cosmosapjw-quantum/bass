// VigilODE directed.rs is included byte-for-byte, with only the host error-type adapter.
#[derive(Debug)] pub enum CoreError { InvalidInput(String), NonFinite(String) }
pub type CoreResult<T> = Result<T, CoreError>;
impl From<CoreError> for String {fn from(e:CoreError)->Self{format!("{e:?}")}}
mod directed;
use directed::Interval as Iv;
fn iv(x:f64)->CoreResult<Iv>{Iv::point(x)}
fn delta(a:f64,b:f64)->CoreResult<Iv>{Iv::exact_sum(a,-b)}
fn midpoint(x:Iv)->f64{x.lo+(x.hi-x.lo)*0.5}
fn pair_emit(cp:&mut Coupler,p:&State,m:&State,g:&OwnedState,tag:&str,ep:f64,stage:usize)->Result<(),String>{
 directed::check_binary64_environment()?;
 let r=map(cp.d.transport.general_history().ok_or("history")?.rays(g.a))?.0;
 let ne=cp.d.energies.len();let mut prim=iv(0.)?;let mut p0=iv(0.)?;let mut m0=iv(0.)?;
 let pe=[&p.gas.photon_energy_ref,&p.gas.photon_inactive_energy_ref];
 let me=[&m.gas.photon_energy_ref,&m.gas.photon_inactive_energy_ref];
 for j in 0..r.len(){let mut z=iv(0.)?;let mut zp=iv(0.)?;let mut zm=iv(0.)?;
  for k in j*ne..(j+1)*ne{
   for l in 0..2{z=z.add(delta(pe[l][k],me[l][k])?)?;zp=zp.add(iv(pe[l][k])?)?;zm=zm.add(iv(me[l][k])?)?;}
   for (a,b) in [(&p.gas.heii_above,&m.gas.heii_above),(&p.gas.hei_middle,&m.gas.hei_middle),(&p.gas.hi_below,&m.gas.hi_below)]{
    let x=a.as_ref().map_or(0.,|t|t.energy_ref[k]);let y=b.as_ref().map_or(0.,|t|t.energy_ref[k]);
    z=z.add(delta(x,y)?)?;zp=zp.add(iv(x)?)?;zm=zm.add(iv(y)?)?;
   }
  }
  prim=prim.add(z.scale(r[j].scale)?)?;p0=p0.add(zp.scale(r[j].scale)?)?;m0=m0.add(zm.scale(r[j].scale)?)?;
 }
 let pm=map(cp.d.general_moments(&p.gas))?.energy;let mm=map(cp.d.general_moments(&m.gas))?.energy;
 let parity=(pm-midpoint(p0)).abs().max((mm-midpoint(m0)).abs());
 if parity>1e-14*pm.abs().max(mm.abs()).max(1e-20){return Err(format!("paired primary parity {parity:e}"))}
 let model=rei_microphysics::HHeModel::controlled_fixture();let chi=model.threshold_ev;let f=cp.d.n_he0_cm3/cp.d.n_h0_cm3;
 let th=delta(p.gas.gas.w_erg_per_h,m.gas.gas.w_erg_per_h)?.div(iv(model.ev_erg)?)?;
 let bind=delta(p.gas.gas.fractions[0],m.gas.gas.fractions[0])?.scale(chi[0])?.add(delta(p.gas.gas.fractions[1],m.gas.gas.fractions[1])?.scale(chi[1])?.scale(f)?)?.add(delta(p.gas.gas.fractions[2],m.gas.gas.fractions[2])?.scale(chi[1]+chi[2])?.scale(f)?)?;
 let(d,_,_)=cp.grid.rays(g)?;let mut cool=iv(0.)?;let mut dg=iv(0.)?;let nc=cp.grid.c.len();let mut cp0=0.;let mut cm0=0.;
 for j in 0..d.len(){let sc=(1./21.)/g.a*d[j];cool=cool.add(delta(p.cr[j],m.cr[j])?.scale(sc)?)?;cp0+=sc*p.cr[j];cm0+=sc*m.cr[j];
  let mut v=iv(0.)?;
  for k in 0..nc{let k0=j*nc+k;let dn=delta(p.dg.n[k0],m.dg.n[k0])?.add(delta(p.dg.dn[k0],m.dg.dn[k0])?)?;let dv=delta(p.dg.v[k0],m.dg.v[k0])?.add(delta(p.dg.dv[k0],m.dg.dv[k0])?)?;
   v=v.add(dv.add(dn.scale(cp.grid.c[k])?)?)?;
  }
  dg=dg.add(v.scale(d[j])?)?;
 }
 dg=dg.scale(cp.grid.cap)?.scale(8.617333262145e-5*2.7255)?.div(iv(g.a)?)?;
 if (cp0-p.cool).abs().max((cm0-m.cool).abs())>1e-14*p.cool.abs().max(m.cool.abs()).max(1e-20){return Err("paired cooling parity".into())}
 let l=&p.gas.ledgers;let k=&m.gas.ledgers;
 let source=delta(l.source_u,k.source_u)?;let tw=delta(l.thermal_work,k.thermal_work)?;let pw=delta(l.photon_work,k.photon_work)?;let bw=delta(l.boundary_u,k.boundary_u)?;let sw=delta(p.work,m.work)?;
 let work=tw.add(pw)?.add(bw)?.add(sw)?;
 let energy=prim.add(th)?.add(bind)?.add(cool)?.add(dg)?.sub(source)?;
 let res=energy.add(work)?;
 let fac=cp.d.n_h0_cm3/g.a.powi(3)*1e6*EV/RHO0;let scale=iv(2.*ep)?;
 let rho=energy.scale(fac)?.div(scale)?;let rr=res.scale(fac)?.div(scale)?;let ww=work.scale(fac)?.div(scale)?;
 let native=(cp.contribution(p,g)?.rho-cp.contribution(m,g)?.rho)/(2.*ep);
 let naive=(cp.ledger(p)?-cp.ledger(m)?)*fac/(2.*ep);
 print!("PAIR,{tag},{ep:.17e},{stage},{:.17e},{native:.17e},{naive:.17e},{parity:.17e}",g.a);
 for v in [prim,th,bind,cool,dg,source,tw,pw,bw,sw,rho,rr,ww]{print!(",{:.17e},{:.17e}",v.lo,v.hi);}println!();
 Ok(())
}
