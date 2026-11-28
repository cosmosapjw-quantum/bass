use bianchi_rustcore::{homogeneous_sky::{field::HarmonicSky,scatter_with,CollisionScheme},kinetic::spin_sht::{index,C64}};
fn main()->Result<(),String>{
 for case in 0..2 {for p in [0.,0.001,-0.001,0.0001,-0.0001,0.00001,-0.00001]{
  let mut s=HarmonicSky::isotropic(4,8,16,true)?;
  s.coefficients[0][index(2,0)]=C64::new(0.2+0.1*p,0.);
  for j in [1,2]{s.coefficients[j][index(2,0)]=C64::new(-0.05+0.02*p,0.);}
  let mut a=s.photons()?;
  for k in 0..3{
   if k>0{
    let base=if case==0{0.}else{0.15};
    let beta=if k==1{[base+0.12*p,-0.3*base+0.03*p,0.07*p]}else{[-0.4*base-0.06*p,base+0.09*p,0.02*p]};
    let tau=if k==1{0.12+0.2*p}else{0.6-0.15*p};
    scatter_with(&mut a,tau,beta,CollisionScheme::Sdirk2)?;
   }
   for (i,x) in a.iter().enumerate(){
    print!("{case},{p:.17e},{k},{i}");
    for v in x.direction(){print!(",{v:.17e}");}
    print!(",{:.17e}",x.weight());
    for v in x.screen().iter().flatten(){print!(",{v:.17e}");}
    println!();
   }
  }
 }}
 Ok(())
}
