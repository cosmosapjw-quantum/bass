use bianchi_rustcore::{kinetic::{owned_thomson::{ThomsonOwner,ThomsonState,ExternalMatter,ExternalContribution},owned_vlasov::{OwnedState,Matter},memory_mixture::{stf_matrix,stf_components},lie_history::RayNode,radiation_feedback::advance_mixture,spin_sht::{index,C64}},homogeneous_sky::{field::HarmonicSky,scatter_with,CollisionScheme}};
const OL:f64=0.684908;const H0:f64=2.1842852410855023e-18;const C_SIG:f64=299792458.*6.6524587051e-29;
struct Table{rows:Vec<Vec<f64>>}
impl ExternalMatter for Table{
 type State=usize;
 fn contribution(&mut self,k:&usize,g:&OwnedState)->Result<ExternalContribution,String>{
 let r=&self.rows[*k];assert!((r[0]-g.a).abs()<2e-15);
 Ok(ExternalContribution{rho:r[1],pressure:[[r[2],r[5],r[6]],[r[5],r[3],r[7]],[r[6],r[7],r[4]]],ne_m3:r[8],photon_rho:r[9]})
 }
 fn advance(&mut self,k:&usize,_:&OwnedState,_:&OwnedState,end:&OwnedState)->Result<usize,String>{
 (*k+1..=(*k+2).min(self.rows.len()-1)).find(|&i|(self.rows[i][0]-end.a).abs()<2e-15).ok_or("clock".into())
 }
}
fn read(p:&str)->Vec<Vec<f64>>{std::fs::read_to_string(p).unwrap().lines().map(|l|l.split(',').map(|x|x.parse().unwrap()).collect()).collect()}
fn node(g:&OwnedState,m:&Matter)->RayNode{let s=stf_matrix(g.s);RayNode{shear:std::array::from_fn(|i|std::array::from_fn(|j|s[(i,j)])),hubble_ratio:g.h,omega_lambda:OL/g.h.powi(2),omega_radiation:m.photon_rho/g.h.powi(2),..Default::default()}}
fn emit(k:usize,stage:usize,p:f64,tag:&str,x:&RayNode){
 print!("geom,{k},{stage},{p:.17e},{tag},{:.17e}",x.hubble_ratio.ln());
 for a in x.shear.iter().flatten(){print!(",{a:.17e}")}println!();
}
fn ray(k:usize,stage:usize,p:f64,tag:&str,s:&[bianchi_rustcore::homogeneous_sky::Photon]){
 for (i,x) in s.iter().enumerate(){print!("ray,{k},{stage},{p:.17e},{tag},{i}");for a in x.direction(){print!(",{a:.17e}")}print!(",{:.17e}",x.weight());for a in x.screen().iter().flatten(){print!(",{a:.17e}")}println!();}
}
fn matter(o:&ThomsonOwner,t:&ThomsonState,tab:&[f64])->Result<Matter,String>{
 let mut m=o.matter(t)?;m.rho+=tab[1];m.photon_rho+=tab[9];
 for (i,j,v) in [(0,0,tab[2]),(1,1,tab[3]),(2,2,tab[4]),(0,1,tab[5]),(0,2,tab[6]),(1,2,tab[7])]{m.pressure[(i,j)]+=v;if i!=j{m.pressure[(j,i)]+=v}}
 Ok(m)
}
fn geom(old:&RayNode,at:&RayNode,dt:f64,m:&Matter)->Result<RayNode,String>{
 advance_mixture(old,at,dt,m.rho/at.hubble_ratio.powi(2),std::array::from_fn(|i|std::array::from_fn(|j|m.pressure[(i,j)]/m.rho)),[0.;3])
}
fn radiation(s:&HarmonicSky,n:&RayNode,dt:f64,tau:f64)->Result<HarmonicSky,String>{
 let mut s=s.clone();let l=RayNode{eta:0.,..n.clone()};let mid=RayNode{eta:dt/2.,..l.clone()};let r=RayNode{eta:dt,..l.clone()};s.stream(&l,&mid)?;let b=s.photons()?;let mut a=b.clone();scatter_with(&mut a,tau,[0.;3],CollisionScheme::Sdirk2)?;s.absorb_delta(&b,&a)?;s.stream(&mid,&r)?;Ok(s)
}
fn main()->Result<(),Box<dyn std::error::Error>>{
 let a=std::env::args().skip(1).collect::<Vec<_>>();let mut tab=Table{rows:read(&a[0])};let plus=read(&a[1]);let minus=read(&a[2]);let o=ThomsonOwner::new(0.03,32,8,16,4,8,16)?;let mut s=o.initial(1./21.,[0.01,0.,0.,0.,0.0075])?;
 for k in 0..4{
  let j=2*k;let du=tab.rows[j][10];let m=matter(&o,&s,&tab.rows[j])?;let n=node(&s.geometry,&m);let mid=geom(&n,&n,du/2.,&m)?;let sm=stf_components(stf_matrix([0.;5])+stf_matrix([0.;5]));let _=sm;
  let mut half=s.clone();half.geometry.a=s.geometry.a*(du/2.).exp();half.geometry.h=mid.hubble_ratio;half.geometry.s=stf_components(s.geometry.f.map(|_|0.)+s.geometry.f.map(|_|0.)+s.geometry.f.map(|_|0.)); // replaced below
  half.geometry.s=stf_components(s.geometry.f.map(|_|0.));let mut mm=s.geometry.f.map(|_|0.);for i in 0..3{for l in 0..3{mm[(i,l)]=mid.shear[i][l];}}half.geometry.s=stf_components(mm);
  half.geometry.f=(stf_matrix(s.geometry.s)*(du/2.)).exp()*s.geometry.f;half.sky=radiation(&s.sky,&n,du/2.,C_SIG*tab.rows[j][8]/(H0*s.geometry.h)*du/2.)?;
  let hm=matter(&o,&half,&tab.rows[j+1])?;let at=node(&half.geometry,&hm);
  for (stage,st,mt,nd,dt,idx) in [(0,&s,&m,&n,du/2.,j),(1,&half,&hm,&at,du,j+1)]{
   let dr:Vec<_>=plus[idx].iter().zip(&minus[idx]).map(|(p,m)|(p-m)/0.02).collect();
   print!("stage,{k},{stage},{dt:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",st.geometry.h,mt.rho,tab.rows[idx][8],dr[8]);
   for v in nd.shear.iter().flatten(){print!(",{v:.17e}")}for i in 0..3{for l in 0..3{print!(",{:.17e}",mt.pressure[(i,l)])}}for v in &dr[1..8]{print!(",{v:.17e}")}println!();
   let slope=dr[1].abs().max(dr[2].abs()).max(dr[3].abs()).max(dr[4].abs()).max(dr[5].abs()).max(dr[6].abs()).max(dr[7].abs()).max(1e-30);
   // Amplify actual forcing in a separate native finite difference fixture, retaining direction.
   let amp=0.01*mt.rho/slope;
   print!("amp,{k},{stage},{amp:.17e}");println!();
   for ep in [0.,0.1,-0.1,0.03,-0.03,0.01,-0.01]{
    let mut p=mt.clone();p.rho+=ep*amp*dr[1];for(i,l,v)in[(0,0,dr[2]),(1,1,dr[3]),(2,2,dr[4]),(0,1,dr[5]),(0,2,dr[6]),(1,2,dr[7])]{p.pressure[(i,l)]+=ep*amp*v;if i!=l{p.pressure[(l,i)]+=ep*amp*v}}
    emit(k,stage,ep,"native",&geom(&n,nd,dt,&p)?);
   }
   let mut sky=s.sky.clone();let l=RayNode{eta:0.,..nd.clone()};let r=RayNode{eta:dt/2.,..l.clone()};sky.stream(&l,&r)?;
   sky.coefficients[0][index(2,0)]+=C64::new(0.15,0.);for j in [1,2]{sky.coefficients[j][index(2,0)]+=C64::new(-0.03,0.);}
   let input=sky.photons()?;ray(k,stage,0.,"input",&input);
   // A resolvable optical-depth control on exactly the native stage incoming sky.
   for ep in [0.,0.001,-0.001,0.0001,-0.0001]{
    let mut rays=input.clone();scatter_with(&mut rays,0.2+0.1*ep,[0.;3],CollisionScheme::Sdirk2)?;ray(k,stage,ep,"control",&rays);
   }
  }
  let (next,idx,_)=o.step_external(&s,&j,&mut tab,du)?;assert_eq!(idx,j+2);s=next;
 }
 Ok(())
}
