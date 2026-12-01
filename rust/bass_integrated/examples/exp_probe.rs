use bass_integrated::{tensor::*, Result};
fn main() -> Result<()> {
    let mut r = rays(4, 8);
    for (i, x) in r.iter_mut().enumerate() {
        let d = [[1.1, 0.08, 0.], [0.08, 0.96, 0.04], [0., 0.04, 1.]];
        let v = mv(d, x.n);
        let s = bass_integrated::math::norm(&v);
        x.n = mul(v, 1. / s);
        (x.e, x.f) = screen(x.n);
        x.w *= det(d) / s.powi(3);
        x.b = [
            0.5 + 0.1 * x.n[1],
            0.4 + 0.1 * x.n[2],
            0.05 * (i as f64).sin(),
        ];
    }
    println!("tau,ray,w,n0,n1,n2,e0,e1,e2,f0,f1,f2,b0,b1,b2");
    for t in [0., 0.01, 1., 10., 100.] {
        let mut a = r.clone();
        scatter_exp(&mut a, t)?;
        for (i, x) in a.iter().enumerate() {
            print!("{t},{i}");
            for v in [x.w]
                .into_iter()
                .chain(x.n)
                .chain(x.e)
                .chain(x.f)
                .chain(x.b)
            {
                print!(",{v:.17e}");
            }
            println!();
        }
    }
    Ok(())
}
