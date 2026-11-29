// Frozen-prepared analytic chemistry Jacobian; explicit cold-branch guard.
let nhe=context.n_he0_cm3/context.a.powi(3);
let gas=IgmGasState::new([x[0],x[1],x[2]],w_ev_per_h_to_erg(x[3])?)?;
let eos=gas.eos(nh,nhe)?;let t=eos.temperature_k;let ne=eos.electron_density_cm3;
let rr=crate::igm_rates::igm_rates(t)?;
if !(t<5500. && rr.dr_cm3_s==0. && rr.ci_cm3_s.iter().all(|&v|v==1e-20)){return Err(err("C4Z cold branch"));}
let a=[nh*(1.-x[0]),nhe*(1.-x[1]-x[2]),nhe*x[1]];
let ion=[nh*x[0],nhe*x[1],nhe*x[2]];
let mut pools:Vec<(&PreparedAbsorption,u8)>=vec![(&context.prepared,if context.birth.is_some(){1}else{0})];
if let Some(b)=&context.birth{pools.push((b,2));}
if let Some(b)=&context.prepared_above{pools.push((b,if context.birth_above.is_some(){1}else{0}));}
if let Some(b)=&context.birth_above{pools.push((b,2));}
if let Some(b)=&context.prepared_middle{pools.push((b,if context.birth_middle.is_some(){1}else{0}));}
if let Some(b)=&context.birth_middle{pools.push((b,2));}
let mut g=[0.;3];let mut dg=[[0.;3];3];
for &(p,k) in &pools{let v=p.c4i_summary(a,nh,dt,k)?;let j=p.c4i_tangent(a,nh,dt,k);for i in 0..3{g[i]+=v[i+2];for l in 0..3{dg[i][l]+=j[i+2][l];}}}
let da=[[-nh,0.,0.,0.],[0.,-nhe,-nhe,0.],[0.,nhe,0.,0.]];
let di=[[nh,0.,0.,0.],[0.,nhe,0.,0.],[0.,0.,nhe,0.]];
let dn=[nh,nhe,2.*nhe,0.];let f=(t/1e6).powf(0.7);let slopes=[-0.6353,-0.6353,-0.7-0.7*f/(1.+f)];
let mut jac=[[0.;4];3];let mut net=[0.;3];
for i in 0..3{
 net[i]=a[i]*(g[i]+ne*rr.ci_cm3_s[i])-ne*ion[i]*rr.rr_cm3_s[i];
 for j in 0..4{
  let dtlog=(if j==3{1./x[3]}else{0.})-dn[j]/(nh+nhe+ne);
  let dp=g[i]*da[i][j]+a[i]*(0..3).map(|l|dg[i][l]*da[l][j]).sum::<f64>();
  let dci=rr.ci_cm3_s[i]*(dn[j]*a[i]+ne*da[i][j]);
  let drr=rr.rr_cm3_s[i]*(dn[j]*ion[i]+ne*di[i][j]+ne*ion[i]*slopes[i]*dtlog);
  jac[i][j]=dp+dci-drr;
 }
}
let analytic=[dt*net[0]/nh,dt*(net[1]-net[2])/nhe,dt*net[2]/nhe];
let aj:[ [f64;4];3]=std::array::from_fn(|i|std::array::from_fn(|j|dt*(if i==0{jac[0][j]/nh}else if i==1{(jac[1][j]-jac[2][j])/nhe}else{jac[2][j]/nhe})));
let mut line=format!("C4Z_RATE,{id},{nh:.17e},{nhe:.17e},{t:.17e},{ne:.17e},{dt:.17e}");
for v in x.into_iter().chain(sc).chain(g).chain(dg.into_iter().flatten()).chain(analytic).chain(g0).chain(aj.into_iter().flatten()).chain(rr.ci_cm3_s).chain(rr.rr_cm3_s){line.push_str(&format!(",{v:.17e}"));}eprintln!("{line}");
