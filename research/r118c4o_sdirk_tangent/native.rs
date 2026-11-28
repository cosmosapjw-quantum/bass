use bianchi_rustcore::{homogeneous_sky::{field::HarmonicSky,scatter_with,CollisionScheme,Photon},kinetic::{spin_sht::{index,C64},lie_history::{LieInitial,initial_lie_node,required_flux}},geom::lie::canonical_diagonal};
fn ray(tag:&str,t:f64,p:f64,i:usize,a:&Photon,b:&Photon){
 print!("R,{tag},{t:.17e},{p:.17e},{i}");
 for v in a.direction(){print!(",{v:.17e}");}print!(",{:.17e}",a.weight());
 for v in a.screen().iter().flatten().chain(b.screen().iter().flatten()){print!(",{v:.17e}");}println!();
}
fn main()->Result<(),String>{
 for t in [0.01,0.1,1.0]{
  for p in [0.,0.001,-0.001,0.0001,-0.0001,0.00001,-0.00001] {
   let mut s=HarmonicSky::isotropic(4,8,16,true)?;
   s.coefficients[0][index(2,0)]=C64::new(0.20+0.10*p,0.);
   s.coefficients[1][index(2,0)]=C64::new(-0.05+0.02*p,0.);
   s.coefficients[2][index(2,0)]=C64::new(-0.05+0.02*p,0.);
   let a=s.photons()?;let mut b=a.clone();
   scatter_with(&mut b,t+0.5*p,[0.;3],CollisionScheme::Sdirk2)?;
   for (i,(x,y)) in a.iter().zip(&b).enumerate(){ray("sky",t,p,i,x,y);}
  }
 }
 for fam in ["I","II","III","IV","V","VI0","VIstar","VII0","VIh:-0.25","VIIh:0.25","VIII","IX"]{
  let(n,a)=canonical_diagonal(fam)?;
  for (scale,s) in [(0.10,0.02),(0.35,0.45),(0.6,0.8)] {
   let n=std::array::from_fn(|i|std::array::from_fn(|j|if i==j{scale*n[i]}else{0.}));
   let shear=[[s,0.1*s,0.07*s],[0.1*s,-0.6*s,0.08*s],[0.07*s,0.08*s,-0.4*s]];
   match initial_lie_node(&LieInitial{shear,n,a:[scale*a,0.,0.]}) {
    Ok(g)=>{let q=required_flux(&g);println!("Q,{fam},{scale},{s},{:.17e},{:.17e},{:.17e}",q[0],q[1],q[2]);}
    Err(e)=>println!("X,{fam},{scale},{s},{e}")
   }
  }
 }
 Ok(())
}
