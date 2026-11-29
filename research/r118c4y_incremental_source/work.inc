 pub fn c4y_work(&self,s:&Stock,a:&OwnedState,b:&OwnedState,call:usize,phase:usize)->Result<f64,String>{
  let fa=a.f.try_inverse().ok_or("work inverse old")?.transpose();let fb=b.f.try_inverse().ok_or("work inverse new")?.transpose();let df=(b.f-a.f).transpose();let mut ans=0.;let mut corr=0.;let nc=self.nc();
  for (i,q) in self.dir.iter().enumerate(){
   let p0:[f64;3]=std::array::from_fn(|j|(0..3).map(|k|fa[(j,k)]*q[k]).sum());let t:[f64;3]=std::array::from_fn(|j|(0..3).map(|k|df[(j,k)]*p0[k]).sum());let dp:[f64;3]=std::array::from_fn(|j|-(0..3).map(|k|fb[(j,k)]*t[k]).sum::<f64>());let d0=p0.iter().map(|v|v*v).sum::<f64>().sqrt();let d1=(0..3).map(|j|(p0[j]+dp[j]).powi(2)).sum::<f64>().sqrt();
   let dn=(0..3).map(|j|dp[j]*(2.*p0[j]+dp[j])).sum::<f64>()/(d0+d1);
   let drop=(d0*(b.a-a.a)/a.a-dn)/b.a;
   let mut e=0.;let mut ec=0.;
   for k in i*nc..(i+1)*nc{let v=s.v[k]+s.dv[k]+self.c[k%nc]*(s.n[k]+s.dn[k]);let y=v-ec;let t=e+y;ec=(t-e)-y;e=t;}
   e*=self.cap*KT0;let v=e*drop;let y=v-corr;let t=ans+y;corr=(t-ans)-y;ans=t;
   let mut l=format!("C4Y_WORK,{call},{phase},{i},{:.17e},{:.17e},{e:.17e},{drop:.17e},{v:.17e}",a.a,b.a);
   for v in q.iter().chain(a.f.iter()).chain(b.f.iter()){l.push_str(&format!(",{v:.17e}"));}
   eprintln!("{l}");
  }Ok(ans)
 }
