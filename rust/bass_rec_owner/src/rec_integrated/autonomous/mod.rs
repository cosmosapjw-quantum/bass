//! Independent native split-domain recombination research. Actual original
//! HyRec effective rate inputs, adjacent diffusion, 313 populations,
//! 314 outgoing history channels. Prescribed geometry, hydrogen-only atom.
use super::{
    line::{Graph, Reader},
    math::*,
};
mod atom;
mod continuum;
mod history;
mod solver;
pub use continuum::{continuum_audit, continuum_run, ff_cell_audit, moving_cell};
pub use history::{actual_memory_audit, memory_audit, positive_history};
pub use solver::{local_response_audit, reference_audit, run, run_finite, run_graph, optical_points, start_scan};
const NV: usize = 311;
const NC: usize = 313;
const NO: usize = 314;
const NR: usize = 32;
const FS: f64 = 1e-14;
const KBN: f64 = 8.617343e-5;
const EI: f64 = 13.598286071938324;
const E21: f64 = 10.198714553953742;
const E32: f64 = 1.8886508433247664;
const E42: f64 = 2.549678638488436;
const SAHA: f64 = 3.016103031869581e21;
const LY: f64 = 4.662899067555897e15;
const COMPTON: f64 = 4.91466895548409e-22;
const HPC: f64 = 1.239841874331e-4;
const MASS: [[f64; 3]; 3] = [
    [1. / 6., 4. / 6., 1. / 6.],
    [0., 1. / 3., 1. / 6.],
    [-1. / 60., 1. / 5., 0.15],
];
const L: [[f64; 3]; 3] = [[1., -3., 2.], [0., 4., -4.], [0., -1., 2.]];
pub type Result<T> = std::result::Result<T, String>;
fn dot(a: &[f64], b: &[f64]) -> f64 {
    sum(a.iter().zip(b).map(|(a, b)| a * b))
}
fn rel(a: &[f64], b: &[f64]) -> f64 {
    sum(a.iter().zip(b).map(|(a, b)| (a - b).powi(2))).sqrt()
        / sum(b.iter().map(|v| v * v)).sqrt().max(1e-300)
}
#[derive(Clone)]
struct Inputs {
    finite: Option<atom::FiniteGrid>,
    alpha: Vec<f64>,
    r: Vec<f64>,
    e: Vec<f64>,
    rates: Vec<f64>,
    init: Vec<f64>,
    nh0: f64,
    tr0: f64,
    scale: f64,
    nu0: f64,
    coef: f64,
    fhe: f64,
    freq: Vec<f64>,
    nu: Vec<f64>,
    ef: Vec<f64>,
    delay: Vec<f64>,
    src: Vec<usize>,
    weights: Vec<f64>,
    u: Vec<f64>,
}
impl Inputs {
    fn load() -> Self {
        let mut r = Reader::new(include_bytes!("../../../data/rec_autonomous/atom.bin"));
        let alpha = r.take(8000);
        let rr = r.take(100);
        let e = r.take(NV);
        let rates = r.take(4 * NV);
        let init = r.take(8);
        let nh0 = r.get();
        let tr0 = r.get();
        let scale = r.get();
        let nu0 = r.get();
        let coef = r.get();
        let fhe = r.get();
        assert_eq!(r.get(), FS);
        let freq = r.take(9);
        let nu = r.take(NV);
        let ef = r.take(NC);
        let delay = r.take(NC);
        let src = r.take(NC).into_iter().map(|v| v as usize).collect();
        let _ = r.take(NR * 3);
        let weights = r.take(NR);
        let u = r.take(17);
        assert!(r.done());
        Self {
            finite: None,
            alpha,
            r: rr,
            e,
            rates,
            init,
            nh0,
            tr0,
            scale,
            nu0,
            coef,
            fhe,
            freq,
            nu,
            ef,
            delay,
            src,
            weights,
            u,
        }
    }
    fn tr(&self, u: f64) -> f64 {
        self.tr0 * (-u).exp()
    }
    fn nh(&self, u: f64) -> f64 {
        self.nh0 * (-3. * u).exp()
    }
    fn graph(&self, mesh: usize, group: usize) -> Result<Graph> {
        let b = match mesh {
            8 => include_bytes!("../../../data/rec_autonomous/graph8.bin").as_slice(),
            16 => include_bytes!("../../../data/rec_autonomous/graph16.bin").as_slice(),
            _ => return Err("mesh".into()),
        };
        Graph::from_binary(b, group)
    }
}
fn planck(x: f64) -> f64 {
    1. / x.exp_m1()
}
fn planck_diff(x: f64, d: f64) -> f64 {
    -x.exp() * (x * d.exp_m1()).exp_m1() / (x.exp_m1() * (x * d.exp()).exp_m1())
}
