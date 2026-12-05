//! R166 VigilODE twin: integrate dF/dt = M(t) F for the sheared Bianchi I photon block of
//! check_los_bianchi_I.py with VigilODE's protected RODAS5P (banded user Jacobian, analytic
//! time derivative, dense output) and write F at the requested times.
//!
//! M(t) = sum_k c_k(t) M_k with complex matrices M_k and coefficients
//!   stream_i: -i k_i(t),  k_i = q_i / A_i,  A_i = (1+t) exp(s_i t/(1+t))
//!   shear_i:  -sigma_i(t), sigma_i = s_i/(1+t)^2
//!   coll:      nu(t) = nu0 (1 - tanh((t - tr)/wr))/2 + nuf
//! The state is real-split and interleaved: y[2a] = Re F_a, y[2a+1] = Im F_a.

use std::fs;
use std::io::Write;
use std::path::Path;
use std::sync::Arc;

use serde_json::Value;
use vigilode::{Atol, CallbackError, Jacobian, Options, Problem, Rodas5p};

#[derive(Clone, Copy)]
enum Coef {
    Stream(usize),
    Shear(usize),
    Coll,
}

struct Model {
    n: usize,
    mats: Vec<Vec<f64>>, // complex n x n, row major, (re, im) interleaved
    coefs: Vec<Coef>,
    s: [f64; 3],
    q: [f64; 3],
    nu: [f64; 4],
}

impl Model {
    /// Complex coefficient c_k(t) and its time derivative.
    fn coef(&self, c: Coef, t: f64) -> ((f64, f64), (f64, f64)) {
        match c {
            Coef::Stream(i) => {
                let a = (1.0 + t) * (self.s[i] * t / (1.0 + t)).exp();
                let k = self.q[i] / a;
                let dk = -k * (1.0 / (1.0 + t) + self.s[i] / (1.0 + t).powi(2));
                ((0.0, -k), (0.0, -dk))
            }
            Coef::Shear(i) => {
                let sg = self.s[i] / (1.0 + t).powi(2);
                let dsg = -2.0 * self.s[i] / (1.0 + t).powi(3);
                ((-sg, 0.0), (-dsg, 0.0))
            }
            Coef::Coll => {
                let [nu0, tr, wr, nuf] = self.nu;
                let x = (t - tr) / wr;
                let v = nu0 * 0.5 * (1.0 - x.tanh()) + nuf;
                let dv = -nu0 * 0.5 / (wr * x.cosh().powi(2));
                ((v, 0.0), (dv, 0.0))
            }
        }
    }

    /// Complex matrix sum_k w_k(t) M_k, using either the coefficients or their derivatives.
    fn matrix(&self, t: f64, derivative: bool) -> Vec<f64> {
        let n = self.n;
        let mut out = vec![0.0; 2 * n * n];
        for (m, &c) in self.mats.iter().zip(&self.coefs) {
            let (val, der) = self.coef(c, t);
            let (cr, ci) = if derivative { der } else { val };
            if cr == 0.0 && ci == 0.0 {
                continue;
            }
            for (o, z) in out.chunks_exact_mut(2).zip(m.chunks_exact(2)) {
                o[0] += cr * z[0] - ci * z[1];
                o[1] += cr * z[1] + ci * z[0];
            }
        }
        out
    }

    fn apply(&self, mat: &[f64], y: &[f64], dy: &mut [f64]) {
        let n = self.n;
        for a in 0..n {
            let (mut re, mut im) = (0.0, 0.0);
            let row = &mat[2 * a * n..2 * (a + 1) * n];
            for b in 0..n {
                let (mr, mi) = (row[2 * b], row[2 * b + 1]);
                let (yr, yi) = (y[2 * b], y[2 * b + 1]);
                re += mr * yr - mi * yi;
                im += mr * yi + mi * yr;
            }
            dy[2 * a] = re;
            dy[2 * a + 1] = im;
        }
    }
}

fn read_f64(path: &Path) -> Vec<f64> {
    let bytes = fs::read(path).expect("matrix file");
    bytes
        .chunks_exact(8)
        .map(|c| f64::from_le_bytes(c.try_into().unwrap()))
        .collect()
}

fn arr3(v: &Value) -> [f64; 3] {
    let a: Vec<f64> = v.as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    [a[0], a[1], a[2]]
}

fn main() {
    let dir = std::env::args().nth(1).expect("usage: r166_vigil_twin <workdir>");
    let dir = Path::new(&dir);
    let spec: Value = serde_json::from_str(&fs::read_to_string(dir.join("spec.json")).unwrap()).unwrap();
    let n = spec["n"].as_u64().unwrap() as usize;
    let lower = spec["lower"].as_u64().unwrap() as usize;
    let upper = spec["upper"].as_u64().unwrap() as usize;
    let mut mats = Vec::new();
    let mut coefs = Vec::new();
    for term in spec["terms"].as_array().unwrap() {
        mats.push(read_f64(&dir.join(term["file"].as_str().unwrap())));
        let c = term["coef"].as_str().unwrap();
        coefs.push(match c {
            "coll" => Coef::Coll,
            _ if c.starts_with("stream") => Coef::Stream(c[6..].parse().unwrap()),
            _ if c.starts_with("shear") => Coef::Shear(c[5..].parse().unwrap()),
            _ => panic!("unknown coefficient {c}"),
        });
    }
    let nu: Vec<f64> = spec["nu"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    let model = Arc::new(Model {
        n,
        mats,
        coefs,
        s: arr3(&spec["s"]),
        q: arr3(&spec["q"]),
        nu: [nu[0], nu[1], nu[2], nu[3]],
    });
    let y0: Vec<f64> = spec["y0"].as_array().unwrap().iter().map(|x| x.as_f64().unwrap()).collect();
    // "banded" (default): band storage with the declared widths; "dense": row-major n x n
    let jac_kind = spec.get("jacobian").and_then(|v| v.as_str()).unwrap_or("banded").to_string();
    let (m1, m2, m3) = (model.clone(), model.clone(), model.clone());
    let width = lower + upper + 1;
    let jacobian = if jac_kind == "dense" {
        Jacobian::dense(move |t, _y, jac| {
            let m = m2.matrix(t, false);
            let nn = m2.n;
            let nr = 2 * nn;
            for a in 0..nn {
                for b in 0..nn {
                    let (x, yv) = (m[2 * (a * nn + b)], m[2 * (a * nn + b) + 1]);
                    jac[2 * a * nr + 2 * b] = x;
                    jac[2 * a * nr + 2 * b + 1] = -yv;
                    jac[(2 * a + 1) * nr + 2 * b] = yv;
                    jac[(2 * a + 1) * nr + 2 * b + 1] = x;
                }
            }
            Ok(())
        })
    } else {
        Jacobian::banded(lower, upper, move |t, _y, band| {
            let m = m2.matrix(t, false);
            let nn = m2.n;
            for a in 0..nn {
                for b in 0..nn {
                    let (x, yv) = (m[2 * (a * nn + b)], m[2 * (a * nn + b) + 1]);
                    if x == 0.0 && yv == 0.0 {
                        continue;
                    }
                    // real block [[x, -y], [y, x]] at rows (2a, 2a+1), columns (2b, 2b+1)
                    for (di, dj, v) in [(0, 0, x), (0, 1, -yv), (1, 0, yv), (1, 1, x)] {
                        let (i, j) = (2 * a + di, 2 * b + dj);
                        if j + lower >= i && j <= i + upper {
                            band[i * width + (j + lower - i)] = v;
                        }
                    }
                }
            }
            Ok(())
        })
    };
    let problem = Problem::new(2 * n, move |t, y, dy| {
        let m = m1.matrix(t, false);
        m1.apply(&m, y, dy);
        Ok::<(), CallbackError>(())
    })
    .jacobian(jacobian)
    .time_derivative(move |t, y, out| {
        let md = m3.matrix(t, true);
        m3.apply(&md, y, out);
        Ok(())
    });
    let opts = Options {
        rtol: spec["rtol"].as_f64().unwrap(),
        atol: Atol::Scalar(spec["atol"].as_f64().unwrap()),
        h0: spec["h0"].as_f64().unwrap(),
        max_steps: 200_000,
        dense_output: true,
        ..Default::default()
    };
    let t0 = spec["t0"].as_f64().unwrap();
    let t1 = spec["t1"].as_f64().unwrap();
    let start = std::time::Instant::now();
    let sol = Rodas5p::solve(&problem, (t0, t1), &y0, &opts).expect("VigilODE run");
    let seconds = start.elapsed().as_secs_f64();
    let mut out = fs::File::create(dir.join("states.bin")).unwrap();
    for t in spec["out_times"].as_array().unwrap() {
        let y = sol.at(t.as_f64().unwrap()).expect("dense output inside the span");
        for v in y {
            out.write_all(&v.to_le_bytes()).unwrap();
        }
    }
    let mut stats = serde_json::to_value(&sol.stats).unwrap();
    if let Some(obj) = stats.as_object_mut() {
        obj.remove("y0");
    }
    let record = serde_json::json!({
        "route": "Rodas5p::solve (protected RODAS5P, fixed method)",
        "jacobian": if jac_kind == "dense" { "dense".to_string() } else { format!("banded({lower},{upper})") },
        "success": sol.is_success(),
        "accepted_steps": sol.t.len() - 1,
        "seconds": seconds,
        "stats": stats,
    });
    fs::write(dir.join("stats.json"), serde_json::to_string_pretty(&record).unwrap()).unwrap();
    println!("VIGIL_TWIN success={} steps={} seconds={:.2}", sol.is_success(), sol.t.len() - 1, seconds);
}
