use bianchi_rustcore::kinetic::{owned_thomson::{ThomsonOwner,ThomsonState,ExternalMatter,ExternalContribution},owned_vlasov::OwnedState,spin_sht::C64};
struct Table{base:Vec<Vec<f64>>,plus:Vec<Vec<f64>>,minus:Vec<Vec<f64>>,p:f64,controlled:bool}
#[derive(Clone)]
struct X{idx:usize,z:f64}
impl ExternalMatter for Table{
 type State=X;
 fn contribution(&mut self,x:&X,g:&OwnedState)->Result<ExternalContribution,String>{
  let k=x.idx;let b=&self.base[k];let a=&self.plus[k];let m=&self.minus[k];let p=self.p;let h=0.01;
  let r=|j:usize|b[j]+p*(a[j]-m[j])/(2.*h)+p*p*((a[j]-b[j])+(m[j]-b[j]))/(2.*h*h);
  if !self.controlled && (b[0]-g.a).abs()>2e-15{return Err("table clock".into())}
  let ext=if self.controlled {3.0*x.z}else{0.};
  let z=if self.controlled{0.1*(x.z-1.)}else{0.};
  Ok(ExternalContribution{rho:r(1)+ext,pressure:[[r(2)+ext*0.4,r(5),r(6)],[r(5),r(3)+ext*0.3,r(7)],[r(6),r(7),r(4)+ext*0.3]],ne_m3:r(8)*z.exp(),photon_rho:r(9)})
 }
 fn advance(&mut self,x:&X,old:&OwnedState,mid:&OwnedState,end:&OwnedState)->Result<X,String>{
  if self.controlled{
   let du=(end.a/old.a).ln();let j=x.idx+if du<0.0015{1}else{2};let sig=bianchi_rustcore::kinetic::memory_mixture::stf_matrix(mid.s);let contract=0.4*sig[(0,0)]+0.3*sig[(1,1)]+0.3*sig[(2,2)];return Ok(X{idx:j,z:x.z*(-du*(4.+contract)).exp()})
  }
  let k=(x.idx+1..=(x.idx+2).min(self.base.len()-1)).find(|&i|(self.base[i][0]-end.a).abs()<2e-15).ok_or("table advance clock")?;
  Ok(X{idx:k,z:x.z})
 }
}
fn read(p:&str)->Vec<Vec<f64>>{std::fs::read_to_string(p).unwrap().lines().map(|l|l.split(',').map(|x|x.parse().unwrap()).collect()).collect()}
fn pack(s:&ThomsonState,x:&X)->Vec<f64>{
 let mut y=vec![s.geometry.h.ln()];y.extend(s.geometry.s);for i in 0..3{for j in 0..3{y.push(s.geometry.f[(i,j)])}}
 for a in &s.sky.coefficients{for z in a{y.extend([z.re,z.im])}}y.push(x.z);y
}
fn unpack(s:&ThomsonState,x:&X,y:&[f64])->(ThomsonState,X){
 let mut z=s.clone();z.geometry.h=y[0].exp();z.geometry.s.copy_from_slice(&y[1..6]);let mut k=6;
 for i in 0..3{for j in 0..3{z.geometry.f[(i,j)]=y[k];k+=1}}
 for a in &mut z.sky.coefficients{for q in a{*q=C64::new(y[k],y[k+1]);k+=2}}
 (z,X{idx:x.idx,z:y[k]})
}
fn perturb(s:&ThomsonState,x:&X,d:&[f64],p:f64)->(ThomsonState,X){
 let v=pack(s,x);let a:Vec<_>=v.iter().zip(d).map(|(a,b)|a+p*b).collect();unpack(s,x,&a)
}
fn init(o:&ThomsonOwner,p:f64,ctrl:bool)->Result<(ThomsonState,X),String>{
 let mut s=o.initial(1./21.,[0.01+if ctrl{0.02*p}else{0.},0.,0.,0.,0.0075])?;
 if ctrl{let den=1.-s.geometry.s.iter().map(|v|v*v).sum::<f64>()/6.;s.geometry.h=(s.geometry.h*s.geometry.h+3.*(1.+p)/den).sqrt();}
 Ok((s,X{idx:0,z:if ctrl{1.+p}else{0.}}))
}
fn sub(a:&[f64],b:&[f64],ep:f64)->Vec<f64>{a.iter().zip(b).map(|(x,y)|(x-y)/ep).collect()}
fn emit(c:i32,ep:f64,k:usize,tag:&str,s:&ThomsonState,x:&X,vals:&[f64],gauss:f64){
 print!("{c},{ep:.17e},{k},{tag},{:.17e},{:.17e},{gauss:.17e}",s.geometry.a,s.geometry.f.determinant());for v in vals{print!(",{v:.17e}")}println!();
}
fn main()->Result<(),Box<dyn std::error::Error>>{
 let a=std::env::args().skip(1).collect::<Vec<_>>();let mut t=Table{base:read(&a[0]),plus:read(&a[1]),minus:read(&a[2]),p:0.,controlled:false};assert_eq!(t.base.len(),9);
 let o=ThomsonOwner::new(0.03,32,8,16,4,8,16)?;
 for c in 1..2{t.controlled=c==1;
  for ep in if c==0{[0.01,0.003,0.001]}else{[0.001,0.0003,0.0001]}{
   let (mut s,mut x)=init(&o,0.,t.controlled)?;let (mut sp,mut xp)=init(&o,ep,t.controlled)?;let(mut sm,mut xm)=init(&o,-ep,t.controlled)?;
   let mut d=sub(&pack(&sp,&xp),&pack(&sm,&xm),2.*ep);
   for k in 0..=4{
    t.p=0.;let g=o.constraint_external(&s,&x,&mut t)?;emit(c,ep,k,"base",&s,&x,&pack(&s,&x),g);
    emit(c,ep,k,"chain",&s,&x,&d,g);
    t.p=ep;let gp=o.constraint_external(&sp,&xp,&mut t)?;emit(c,ep,k,"plus",&sp,&xp,&pack(&sp,&xp),gp);
    t.p=-ep;let gm=o.constraint_external(&sm,&xm,&mut t)?;emit(c,ep,k,"minus",&sm,&xm,&pack(&sm,&xm),gm);
    if k==4{break}
    let du=if t.controlled{0.002}else{t.base[x.idx][10]};
    let (ls,lx)=perturb(&s,&x,&d,ep);let (rs,rx)=perturb(&s,&x,&d,-ep);
    t.p=ep;let (lp,lxp,_)=o.step_external(&ls,&lx,&mut t,du)?;
    t.p=-ep;let (lm,lxm,_)=o.step_external(&rs,&rx,&mut t,du)?;
    d=sub(&pack(&lp,&lxp),&pack(&lm,&lxm),2.*ep);
    t.p=0.;let(ns,nx,_)=o.step_external(&s,&x,&mut t,du)?;s=ns;x=nx;
    t.p=ep;let(ns,nx,_)=o.step_external(&sp,&xp,&mut t,du)?;sp=ns;xp=nx;
    t.p=-ep;let(ns,nx,_)=o.step_external(&sm,&xm,&mut t,du)?;sm=ns;xm=nx;
   }
  }
 }
 Ok(())
}
