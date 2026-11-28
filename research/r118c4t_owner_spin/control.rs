use bianchi_rustcore::{kinetic::{owned_thomson::{ThomsonOwner,ThomsonState,ExternalMatter,ExternalContribution},owned_vlasov::OwnedState,spin_sht::{SpinSht,evaluate_at,index,C64},lie_hierarchy::{LieHierarchy,lie_data},lie_history::RayNode,memory_mixture::stf_matrix},geom::lie::photon_potentials};
fn read(p:&str)->Vec<Vec<f64>>{std::fs::read_to_string(p).unwrap().lines().map(|l|l.split(',').map(|x|x.parse().unwrap()).collect()).collect()}
struct Table{base:Vec<Vec<f64>>,der:Vec<Vec<f64>>,p:f64,c:usize}
impl ExternalMatter for Table{
 type State=usize;
 fn contribution(&mut self,k:&usize,g:&OwnedState)->Result<ExternalContribution,String>{
 let b=&self.base[*k];let d=&self.der[*k];assert!((b[0]-g.a).abs()<2e-15);let amp=if self.c==0{1.}else{1e16};let n=if self.c==0{1.}else{1e4};
 let r=|j:usize|b[j]+self.p*amp*d[j];
 Ok(ExternalContribution{rho:r(1),pressure:[[r(2),r(5),r(6)],[r(5),r(3),r(7)],[r(6),r(7),r(4)]],ne_m3:n*(b[8]+self.p*d[8]),photon_rho:r(9)})
 }
 fn advance(&mut self,k:&usize,_:&OwnedState,_:&OwnedState,end:&OwnedState)->Result<usize,String>{
 (*k+1..=(*k+2).min(self.base.len()-1)).find(|&j|(self.base[j][0]-end.a).abs()<2e-15).ok_or("table clock".into())
 }
}
fn emit(o:&ThomsonOwner,s:&ThomsonState,c:usize,p:f64,k:usize,g:f64)->Result<(),String>{
 print!("state,{c},{p:0.17e},{k},{:0.17e},{:0.17e},{g:0.17e}",s.geometry.a,s.geometry.h.ln());for z in s.geometry.s{print!(",{z:0.17e}")}for i in 0..3{for j in 0..3{print!(",{:0.17e}",s.geometry.f[(i,j)])}}for a in &s.sky.coefficients{for z in a{print!(",{:0.17e},{:0.17e}",z.re,z.im)}}println!();
 let m=o.matter(s)?;print!("matter,{c},{p:0.17e},{k},{:0.17e}",m.rho);for i in 0..3{for j in 0..3{print!(",{:0.17e}",m.pressure[(i,j)])}}println!();Ok(())
}
fn main()->Result<(),Box<dyn std::error::Error>>{
 let a=std::env::args().skip(1).collect::<Vec<_>>();
 if a[0]=="basis"{
  let h=LieHierarchy::new(4,true,4.)?;
  for b in 0..5{let mut v=[0.;5];v[b]=1.;let m=stf_matrix(v);let d=RayNode{shear:std::array::from_fn(|i|std::array::from_fn(|j|m[(i,j)])),..Default::default()};let pot=photon_potentials(&lie_data(&d));
   for s in 0..3{for j in 0..25{let mut x=h.zero_state();x[s][j]=C64::new(1.,0.);let mut y=h.zero_state();h.rhs(&pot,&x,&mut y);for i in 0..25{let z=y[s][i];if z.norm_sqr()!=0.{println!("G,{b},{s},{i},{j},{:0.17e},{:0.17e}",z.re,z.im)}}}}
  }
  let sht=SpinSht::new(4,8,16)?;
  for (i,(n,w)) in sht.grid.ehat.chunks_exact(3).zip(&sht.grid.w).enumerate(){println!("grid,{i},{:0.17e},{:0.17e},{:0.17e},{w:0.17e}",n[0],n[1],n[2]);}
  for (g,r) in read(&a[1]).iter().enumerate(){let e=[r[0],r[1],r[2]];for (s,h) in [0i64,2,-2].into_iter().enumerate(){for j in 0..25{let mut v=vec![C64::new(0.,0.);25];v[j]=C64::new(1.,0.);let z=evaluate_at(h,&v,4,e);println!("Y,{g},{s},{j},{:0.17e},{:0.17e}",z.re,z.im);}}}
  return Ok(())
 }
 let mut base=read(&a[0]);for (k,row) in base.iter_mut().enumerate(){row[0]=(1./21.)*(0.001*k as f64).exp();row[10]=if k%2==0{0.002}else{0.};}let plus=read(&a[1]);let minus=read(&a[2]);let der=plus.iter().zip(minus).map(|(p,m)|p.iter().zip(m).map(|(a,b)|(a-b)/0.02).collect()).collect();
 let mut t=Table{base,der,p:0.,c:0};let o=ThomsonOwner::new(0.03,32,8,16,4,8,16)?;
 for c in 0..2{t.c=c;let eps=if c==0{vec![0.]}else{vec![0.,0.003,-0.003,0.001,-0.001,0.0003,-0.0003]};
 for p in eps{t.p=p;let mut s=o.initial(1./21.,[0.01,0.,0.,0.,0.0075])?;
 if c==1{s.sky.coefficients[0][index(2,0)]=C64::new(0.15,0.);for j in [1,2]{s.sky.coefficients[j][index(2,0)]=C64::new(-0.03,0.);}}
 let mut k=0;for j in 0..=4{emit(&o,&s,c,p,j,o.constraint_external(&s,&k,&mut t)?)?;if j<4{let du=t.base[k][10];let (s1,k1,_)=o.step_external(&s,&k,&mut t,du)?;s=s1;k=k1;}}
 }}
 Ok(())
}
