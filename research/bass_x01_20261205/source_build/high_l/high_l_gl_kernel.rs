#![allow(dead_code)]
mod thermo {
    #[cfg(not(feature = "fixed"))] #[path="before.rs"] pub mod fd;
    #[cfg(feature = "fixed")] #[path="fixed.rs"] pub mod fd;
}
mod kinetic { pub mod pstf; pub mod pstf_gen; pub mod quad; }
fn main(){
    let input=std::io::read_to_string(std::io::stdin()).unwrap();
    for (time,line) in input.lines().enumerate(){
        let f:Vec<f64>=line.split_whitespace().map(|s|s.parse().unwrap()).collect();
        let a=[f[0],f[1],f[2]]; let v=[f[3],f[4],f[5]];
        for l in 0..=4{for i in -1..=1{
            let values=kinetic::quad::j_moment_tilted(&a,&v,0.7,l,i,0.0,0);
            print!("{time} {l} {i}");
            for z in values{print!(" {z:.17e}");} println!();
        }}
    }
    for n in [1,3,7,24,64,95,96]{
        let (xs,ws)=thermo::fd::gauss_legendre_nodes(n);
        for (i,(z,w)) in xs.iter().zip(ws).enumerate(){println!("g {n} {i} {z:.17e} {w:.17e}");}
    }
}
