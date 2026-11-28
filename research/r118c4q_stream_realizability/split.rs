use bianchi_rustcore::{homogeneous_sky::{field::HarmonicSky,scatter_with,CollisionScheme},kinetic::{lie_hierarchy::{LieHierarchy,lie_data},lie_history::RayNode,spin_sht::{index,C64}},geom::lie::{photon_potentials,LieData}};
type State=Vec<Vec<C64>>;
fn ax(y:&State,k:&State,s:f64)->State{y.iter().zip(k).map(|(a,b)|a.iter().zip(b).map(|(v,w)|*v+*w*s).collect()).collect()}
fn lin(h:&LieHierarchy,d:&LieData,dd:&LieData,y:&State,dy:&State)->(State,State){
 let mut k=h.zero_state();let mut dk=h.zero_state();let mut extra=h.zero_state();
 h.rhs(&photon_potentials(d),y,&mut k);h.rhs(&photon_potentials(d),dy,&mut dk);h.rhs(&photon_potentials(dd),y,&mut extra);(k,ax(&dk,&extra,1.))
}
fn node(case:usize,side:usize,p:f64)->RayNode{
 let s=if case==0{0.035}else{0.37};let f=1.+0.3*side as f64;
 let mut n=RayNode::default();n.eta=if side==0{0.}else{if case==0{0.08+0.02*p}else{0.36+0.02*p}};
 n.shear=[[s*f+0.04*p,0.013-0.02*p,0.],[0.013-0.02*p,-0.6*s*f-0.01*p,0.008*p],[0.,0.008*p,-0.4*s*f-0.03*p]];
 // Class A N, A=0: Jacobi N A =0. No dynamical Einstein evolution is assumed.
 n.n=[[0.1*f+0.015*p,0.,0.],[0.,0.04,0.],[0.,0.,-0.03*f]];
 n.rotation=[0.01+0.02*p,-0.015*p,0.02*f];n
}
fn dnode(side:usize)->LieData{let mut d=LieData::default();let _=side;d.shear=[[0.04,-0.02,0.],[-0.02,-0.01,0.008],[0.,0.008,-0.03]];d.n[0][0]=0.015;d.rotation=[0.02,-0.015,0.];d}
fn count(h:&LieHierarchy,l:&RayNode,r:&RayNode)->usize{
 let norm=|d:&LieData|d.shear.iter().flatten().map(|v|v*v).sum::<f64>().sqrt()+d.n.iter().flatten().map(|v|v*v).sum::<f64>().sqrt()+d.a.iter().map(|v|v*v).sum::<f64>().sqrt()+d.rotation.iter().map(|v|v*v).sum::<f64>().sqrt();
 (((r.eta-l.eta).abs()*(h.lmax as f64+2.+h.carrier)*norm(&lie_data(l)).max(norm(&lie_data(r)))/0.5).ceil().max(1.))as usize
}
fn tangent(h:&LieHierarchy,y:&State,dy:&State,l:&RayNode,r:&RayNode)->(State,State,usize){
 let ct=count(h,l,r);let dt=r.eta-l.eta;let ddt=0.02;let hh=dt/ct as f64;let dh=ddt/ct as f64;
 let (mut y,mut dy)=(y.clone(),dy.clone());let dl=dnode(0);let dr=dnode(1);let l=lie_data(l);let r=lie_data(r);
 for j in 0..ct{
  let a=j as f64/ct as f64;let b=(j as f64+0.5)/ct as f64;let c=(j+1)as f64/ct as f64;
  let (k1,d1)=lin(h,&l.lerp(&r,a),&dl.lerp(&dr,a),&y,&dy);
  let (k2,d2)=lin(h,&l.lerp(&r,b),&dl.lerp(&dr,b),&ax(&y,&k1,hh/2.),&ax(&ax(&dy,&d1,hh/2.),&k1,dh/2.));
  let (k3,d3)=lin(h,&l.lerp(&r,b),&dl.lerp(&dr,b),&ax(&y,&k2,hh/2.),&ax(&ax(&dy,&d2,hh/2.),&k2,dh/2.));
  let (k4,d4)=lin(h,&l.lerp(&r,c),&dl.lerp(&dr,c),&ax(&y,&k3,hh),&ax(&ax(&dy,&d3,hh),&k3,dh));
  let k=ax(&ax(&ax(&k1,&k2,2.),&k3,2.),&k4,1.);let dk=ax(&ax(&ax(&d1,&d2,2.),&d3,2.),&d4,1.);
  y=ax(&y,&k,hh/6.);dy=ax(&ax(&dy,&dk,hh/6.),&k,dh/6.);
 }
 let decay=(-4.*dt).exp();
 dy=ax(&dy,&y,-4.*ddt);for a in y.iter_mut().chain(dy.iter_mut()){for z in a{*z*=decay;}}
 (y,dy,ct)
}
fn sky(p:f64)->Result<HarmonicSky,String>{let mut a=HarmonicSky::isotropic(4,8,16,true)?;a.coefficients[0][index(2,0)]=C64::new(0.2+0.1*p,0.);for j in [1,2]{a.coefficients[j][index(2,0)]=C64::new(-0.05+0.02*p,0.);}Ok(a)}
fn emit(case:usize,p:f64,stage:i32,ct:usize,s:&[bianchi_rustcore::homogeneous_sky::Photon]){
 for (i,x) in s.iter().enumerate(){print!("{case},{p:.17e},{stage},{ct},{i}");for v in x.direction(){print!(",{v:.17e}");}print!(",{:.17e}",x.weight());for v in x.screen().iter().flatten(){print!(",{v:.17e}");}println!();}
}

fn stokes_delta(vals:&[f64],n:&[f64])->[f64;3]{
 let th=n[2].clamp(-1.,1.).acos();let ph=n[1].atan2(n[0]);
 let t=[th.cos()*ph.cos(),th.cos()*ph.sin(),-th.sin()];let p=[-ph.sin(),ph.cos(),0.];
 let mul=|a:[f64;3],b:[f64;3]|(0..3).map(|i|(0..3).map(|j|a[i]*vals[3*i+j]*b[j]).sum::<f64>()).sum::<f64>();
 [vals[0]+vals[4]+vals[8],mul(t,t)-mul(p,p),2.*mul(t,p)]
}
fn main()->Result<(),String>{
 let path=std::env::args().nth(1).ok_or("delta input")?;
 let raw=std::fs::read_to_string(path).map_err(|e|e.to_string())?;
 let rows=raw.lines().map(|l|l.split(',').map(str::parse::<f64>).collect::<Result<Vec<_>,_>>()).collect::<Result<Vec<_>,_>>().map_err(|e|e.to_string())?;
 let h=LieHierarchy::new(4,true,4.)?;let sht=bianchi_rustcore::kinetic::spin_sht::SpinSht::new(4,8,16)?;
 for c in 0..2{
  let mut s=sky(0.)?;let mut ds=h.zero_state();ds[0][index(2,0)]=C64::new(0.1,0.);for j in [1,2]{ds[j][index(2,0)]=C64::new(0.02,0.);}
  let l=node(c,0,0.);let r=node(c,1,0.);let (mut y,mut dy,_)=tangent(&h,&s.coefficients,&ds,&l,&r);
  let mut z=[Vec::new(),Vec::new(),Vec::new()];let mut dz=[Vec::new(),Vec::new(),Vec::new()];
  for j in 0..sht.len(){let row=&rows[c*sht.len()+j];let n=&sht.grid.ehat[3*j..3*j+3];let a=stokes_delta(&row[..9],n);let b=stokes_delta(&row[9..],n);for k in 0..3{z[k].push(a[k]);dz[k].push(b[k]);}}
  let z=sht.from_stokes(&z[0],&z[1],&z[2]);let dz=sht.from_stokes(&dz[0],&dz[1],&dz[2]);
  y=ax(&y,&z.to_vec(),1.);dy=ax(&dy,&dz.to_vec(),1.);
  let mut rr=r.clone();rr.eta+=r.eta-l.eta;
  let (y,dy,ct)=tangent(&h,&y,&dy,&r,&rr);s.coefficients=y;emit(c,0.,2,ct,&s.photons()?);s.coefficients=dy;emit(c,0.,3,ct,&s.photons()?);
  for p in [0.,0.001,-0.001,0.0001,-0.0001,0.00001,-0.00001]{
   let l=node(c,0,p);let r=node(c,1,p);let mut s=sky(p)?;s.stream(&l,&r)?;let b=s.photons()?;let mut a=b.clone();let v=0.15*c as f64;scatter_with(&mut a,0.3+0.1*p,[v+0.12*p,-0.3*v+0.03*p,0.07*p],CollisionScheme::Sdirk2)?;s.absorb_delta(&b,&a)?;
   let mut rr=r.clone();rr.eta+=r.eta-l.eta;assert_eq!(ct,count(&h,&r,&rr));s.stream(&r,&rr)?;emit(c,p,0,ct,&s.photons()?);
  }
 }
 Ok(())
}
