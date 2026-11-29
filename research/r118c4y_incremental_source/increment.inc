// Research-only frozen-prepared chemistry increment map. No mutation of accepted state.
                {
                    static C4Y_COUNT:std::sync::atomic::AtomicUsize=std::sync::atomic::AtomicUsize::new(0);
                    let id=C4Y_COUNT.fetch_add(1,std::sync::atomic::Ordering::Relaxed);
                    if [1,23].contains(&id) {
                        let probe=||->Result<(),ForwardError>{
                            let source=|z:[f64;4]|->Result<([f64;4],[f64;3]),ForwardError>{
                                let (_,_,r)=context.evaluate(z,dt)?;
                                let gg=[dt*r.fraction_dt[0],dt*r.fraction_dt[1],dt*r.fraction_dt[2],dt*r.w_dt_erg_per_h_s/c.ev_erg];
                                let a=dt/(nh*c.ev_erg);
                                Ok((gg,[a*r.escape_erg_cm3_s,a*r.cmb_to_gas_erg_cm3_s,a*r.photo_input_erg_cm3_s]))
                            };
                            let (g0,o0)=source(x)?;
                            let oldx=[context.gas.fractions[0],context.gas.fractions[1],context.gas.fractions[2],old_w];
                            let sc=[oldx[0].abs().max(1e-8),oldx[1].abs().max(1e-8),x[2].abs().max(1e-10),old_w.abs().max(1e-6)];
                            let mut mats=[[[0.;4];4];2];
                            for (k,amp) in [1e-3,1e-4].into_iter().enumerate(){
                                for j in 0..4{
                                    let h=amp*sc[j];let mut zp=x;let mut zm=x;zp[j]+=h;zm[j]-=h;
                                    let (gp,_)=source(zp)?;let gm=source(zm);
                                    for i in 0..4 {
                                        let df=if let Ok((ref g,_))=gm{(gp[i]-g[i])/(zp[j]-zm[j])}else{(gp[i]-g0[i])/(zp[j]-x[j])};
                                        mats[k][i][j]= (if i==j{1.}else{0.})-df*sc[j]/sc[i];
                                    }
                                }
                            }
                            let A=mats[1];
                            let gain=(0..4).map(|i|(0..4).map(|j|((if i==j{1.}else{0.})-A[i][j]).abs()).sum::<f64>()).fold(0.,f64::max);
                            let mut line=format!("C4Y_BASE,{id},{:.17e},{:.17e},{:.17e}",old.a,dt,gain);
                            for v in x.into_iter().chain(oldx).chain(sc).chain(g0).chain(o0).chain(residual).chain(mats.into_iter().flatten().flatten()){line.push_str(&format!(",{v:.17e}"));}
                            eprintln!("{line}");
                            for j in [0,1,3]{
                              for amp in [1e-3,1e-8,1e-13]{
                                let mut b=[0.;4];b[j]=amp;let lin=solve4(A,b)?;
                                let mut d=lin;let mut rr=[0.;4];let mut actual=[0.;4];let mut obs=[0.;3];let mut dgg=[0.;4];let mut nit=0;let mut ok=true;
                                for k in 0..8{
                                  nit=k+1;
                                  let zz=std::array::from_fn(|i|x[i]+sc[i]*d[i]);
                                  match source(zz){
                                    Ok((g,o))=>{
                                      dgg=std::array::from_fn(|i|g[i]-g0[i]);obs=std::array::from_fn(|i|o[i]-o0[i]);actual=std::array::from_fn(|i|(zz[i]-x[i])/sc[i]);
                                      rr=std::array::from_fn(|i|d[i]-b[i]-dgg[i]/sc[i]);
                                      if rr.iter().map(|x|x.abs()).fold(0.,f64::max)<=amp*2e-12{break;}
                                      let step=solve4(A,rr.map(|r|-r))?;
                                      d=std::array::from_fn(|i|d[i]+step[i]);
                                    },Err(_)=>{ok=false;break;}
                                  }
                                }
                                // Re-evaluate at the final d, even if the cap was reached.
                                if ok {
                                  let zz=std::array::from_fn(|i|x[i]+sc[i]*d[i]);
                                  match source(zz){
                                    Ok((g,o))=>{dgg=std::array::from_fn(|i|g[i]-g0[i]);obs=std::array::from_fn(|i|o[i]-o0[i]);actual=std::array::from_fn(|i|(zz[i]-x[i])/sc[i]);rr=std::array::from_fn(|i|d[i]-b[i]-dgg[i]/sc[i]);},
                                    Err(_)=>{ok=false;}
                                  }
                                }
                                if !ok{eprintln!("C4Y_REFUSED,{id},{j},{amp:.17e}");continue;}
                                let mut line=format!("C4Y_ROOT,{id},{j},{amp:.17e},{nit}");
                                for v in lin.into_iter().chain(d).chain(actual).chain(rr).chain(dgg).chain(obs){line.push_str(&format!(",{v:.17e}"));}
                                eprintln!("{line}");
                              }
                            }
                            Ok(())
                        };
                        if let Err(e)=probe(){eprintln!("C4Y_ERROR,{id},{e:?}");}
                    }
                }
