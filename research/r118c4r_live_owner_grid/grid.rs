use bianchi_rustcore::{homogeneous_sky::{Photon,scatter_with,CollisionScheme,moments,field::HarmonicSky},kinetic::{sphere::SphereGrid,spin_sht::{evaluate_at,index,C64}}};
fn grid(k:usize)->Vec<([f64;3],f64)>{
 let (nt,np)=if k==2{(16,32)}else if k==3{(24,48)}else{(8,16)};let g=SphereGrid::new(nt,np);
 let base:Vec<_>=g.ehat.chunks_exact(3).zip(g.w).map(|(e,w)|([e[0],e[1],e[2]],w)).collect();
 if k!=1{return base}
 let th=0.73_f64;let(c,s)=(th.cos(),th.sin());
 let mut out=Vec::new();for (e,w) in base{out.push((e,w/2.));out.push(([c*e[0]+s*e[2],e[1],-s*e[0]+c*e[2]],w/2.));}out
}
fn stokes(p:&Photon)->[f64;3]{
 let e=p.direction();let s=p.screen();let th=e[2].clamp(-1.,1.).acos();let ph=e[1].atan2(e[0]);
 let t=[th.cos()*ph.cos(),th.cos()*ph.sin(),-th.sin()];let v=[-ph.sin(),ph.cos(),0.];
 let dot=|a:[f64;3],b:[f64;3]|(0..3).map(|i|(0..3).map(|j|a[i]*s[i][j]*b[j]).sum::<f64>()).sum::<f64>();
 [s[0][0]+s[1][1]+s[2][2],dot(t,t)-dot(v,v),2.*dot(t,v)]
}
fn project(rays:&[Photon])->Vec<C64>{
 let mut out=vec![C64::new(0.,0.);75];
 for p in rays{let e=p.direction();let w=p.weight();let [i,q,u]=stokes(p);let v=[C64::new(i-1.,0.),C64::new(q,u),C64::new(q,-u)];
  for (j,h) in [0i64,2,-2].into_iter().enumerate(){for l in (h.unsigned_abs()as usize)..=4{for m in -(l as i64)..=l as i64{let k=index(l,m);let mut c=vec![C64::new(0.,0.);25];c[k]=C64::new(1.,0.);out[j*25+k]+=evaluate_at(h,&c,4,e).conj()*v[j]*w;}}}
 }out
}
fn main()->Result<(),String>{
 for c in 0..3{let b=[0.0,0.15,0.4][c];let v=[b,-0.2*b,0.1*b];let mut sky0=HarmonicSky::isotropic(4,8,16,true)?;
  for k in 0..4{let g=grid(k);let mut rays=g.iter().map(|(n,w)|Photon::isotropic(*n,*w)).collect::<Result<Vec<_>,_>>()?;
   let old=rays.clone();let start=std::time::Instant::now();scatter_with(&mut rays,0.7,v,CollisionScheme::Sdirk2)?;let sec=start.elapsed().as_secs_f64();let start=std::time::Instant::now();let y=project(&rays);let proj=start.elapsed().as_secs_f64();let m=moments(&rays)?;
   print!("{c},{k},{},{sec:.17e},{proj:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",rays.len(),m.energy,m.minimum_intensity,m.minimum_screen_eigenvalue,m.max_screen_leak);
   for z in y{print!(",{:.17e},{:.17e}",z.re,z.im)}println!();
   if k==0{sky0=HarmonicSky::isotropic(4,8,16,true)?;sky0.absorb_delta(&old,&rays)?;print!("native,{c}");for a in &sky0.coefficients{for z in a{print!(",{:.17e},{:.17e}",z.re,z.im)}}println!();}
  }
 }
 Ok(())
}
