mod kernel;
use kernel::*;
use rayon::prelude::*;
use std::{hint::black_box, io::Write, time::Instant};

#[derive(Copy, Clone, Debug)]
enum Policy {
    Fixed(Method),
    Auto,
}
impl Policy {
    fn name(self) -> &'static str {
        match self {
            Policy::Fixed(m) => m.name(),
            Policy::Auto => "auto",
        }
    }
}
const POLICIES: [Policy; 3] = [
    Policy::Fixed(Method::Rk4),
    Policy::Fixed(Method::Sdirk2),
    Policy::Auto,
];

#[derive(Clone, Debug, PartialEq)]
struct Record {
    route: [Method; 3],
    acc: Work,
    error: f64,
    budget: f64,
    drift: f64,
    end: State,
}

fn measure<const V: bool>(policy: Policy, rtol: f64, samples: usize) -> Record {
    let mut rec = Record {
        route: [Method::Rk4; 3],
        acc: Work::default(),
        error: 0.,
        budget: 0.,
        drift: 0.,
        end: INITIAL,
    };
    let mut previous = Method::Rk4;
    let mut truth = INITIAL;
    for (i, b) in BLOCKS.into_iter().enumerate() {
        let m = match policy {
            Policy::Auto => route(previous, b.width * b.rate).unwrap(),
            Policy::Fixed(m) => m,
        };
        let r =
            integrate::<V>(b, m, rec.end, truth, rtol, samples).expect("finite Thomson segment");
        rec.route[i] = m;
        rec.acc.accepted += r.work.accepted;
        rec.acc.rejected += r.work.rejected;
        rec.acc.rhs += r.work.rhs;
        rec.acc.solves += r.work.solves;
        rec.error = rec.error.max(r.error);
        rec.budget += r.budget;
        rec.drift = rec.drift.max(r.drift);
        rec.end = r.endpoint;
        previous = m;
        truth = b.exact(truth, b.width);
    }
    rec
}
type Job = (Policy, f64, usize);
fn jobs(mode: &str) -> Vec<Job> {
    if mode == "sampling" {
        return [13, 25, 49, 97]
            .iter()
            .map(|&n| (Policy::Auto, 1e-8, n))
            .collect();
    }
    [1e-5, 1e-7, 1e-9]
        .iter()
        .flat_map(|&tol| POLICIES.map(|p| (p, tol, 25)))
        .collect()
}
fn batch<const V: bool>(cases: &[Job], parallel: bool) -> Vec<Record> {
    let run = |&(p, t, n): &Job| measure::<V>(p, t, n);
    // Indexed par_iter preserves order of output rows. No shared reductions.
    if parallel {
        cases.par_iter().map(run).collect()
    } else {
        cases.iter().map(run).collect()
    }
}
fn records(label: &str, cases: &[Job], rows: &[Record]) -> String {
    let mut out = Vec::new();
    writeln!(
        out,
        "{{\"scheme\":\"rust-native-thomson-v1\",\"mode\":\"{label}\",\"rows\":["
    )
    .unwrap();
    for (i, (&(policy, tol, n), r)) in cases.iter().zip(rows).enumerate() {
        let selected = r.route.map(|m| m.name());
        let a = r.acc;
        writeln!(out,"{{\"policy\":\"{}\",\"rtol\":{:e},\"samples\":{},\"selected\":{:?},\"endpoint\":{:?},\"max_sample_error\":{:e},\"residual_envelope\":{:e},\"monopole_drift\":{:e},\"accepted\":{},\"rejected\":{},\"integration_rhs_calls\":{},\"diagnostic_rhs_calls\":{},\"block_solves\":{}}}{}",
            policy.name(),tol,n,selected,r.end,r.error,r.budget,r.drift,a.accepted,a.rejected,
            a.rhs,6*(n-1),a.solves,if i+1==rows.len(){""}else{","}).unwrap();
    }
    out.extend_from_slice(b"]}\n");
    String::from_utf8(out).unwrap()
}

fn validate(cases: &[Job], rows: &[Record]) {
    for ((policy, rtol, _), r) in cases.iter().zip(rows) {
        assert!(r.error < r.budget && r.error < 15. * rtol, "{:?}", r);
        assert!(r.drift < 1e-13);
        if matches!(policy, Policy::Auto) {
            assert_eq!(r.route, [Method::Rk4, Method::Sdirk2, Method::Rk4]);
        }
    }
}

fn controls() {
    use Method::*;
    for l in 0..=3 {
        let quadrature = bianchi_rustcore::kinetic::collision::eigenvalue_numeric(l, 24);
        let analytic = bianchi_rustcore::kinetic::collision::eigenvalue(l);
        assert!((quadrature - analytic).abs() < 1e-13);
    }
    assert_eq!(route(Rk4, 4.), Ok(Rk4));
    assert_eq!(route(Sdirk2, 4.), Ok(Sdirk2));
    assert_eq!(route(Sdirk2, 0.), Ok(Rk4));
    assert_eq!(route(Rk4, 9.), Ok(Sdirk2));
    for bad in [-1., f64::NAN, f64::INFINITY] {
        assert!(route(Rk4, bad).is_err());
    }
    for b in [
        Block {
            width: 1.,
            rate: 0.,
            omega: 1.,
        },
        Block {
            width: 1.,
            rate: 3.,
            omega: 0.,
        },
        Block {
            width: 1.,
            rate: 0.3,
            omega: -2.,
        },
    ] {
        // Derivative of the independent exponential at zero (analytic).
        let y = INITIAL;
        let analytic = [
            0.,
            -b.rate * y[1] - b.omega * y[2],
            b.omega * y[1] - b.rate * y[2],
            -0.9 * b.rate * y[3],
        ];
        assert!(difference_norm(b.rhs(y), analytic) < 1e-14);
        for m in [Rk4, Sdirk2] {
            let rest = [1., 0., 0., 0.];
            assert_eq!(
                integrate::<true>(b, m, rest, rest, 1e-9, 25)
                    .unwrap()
                    .endpoint,
                rest
            );
            let measured = integrate::<true>(b, m, INITIAL, INITIAL, 1e-9, 25).unwrap();
            assert!(
                measured.error < 1.5e-8,
                "{m:?} rate={} omega={} error={}",
                b.rate,
                b.omega,
                measured.error
            );
        }
    }
    let invalid = Block {
        width: 0.,
        rate: 1.,
        omega: 0.,
    };
    assert!(integrate::<true>(invalid, Rk4, INITIAL, INITIAL, 1e-7, 25).is_err());
    for mode in ["physics", "sampling"] {
        let c = jobs(mode);
        let reference = batch::<false>(&c, false);
        let actual = batch::<true>(&c, true);
        assert_eq!(actual, reference);
        validate(&c, &actual);
        if mode == "sampling" {
            for ab in actual.windows(2) {
                assert!(ab[1].budget < ab[0].budget);
                assert_eq!(ab[1].acc, ab[0].acc);
            }
        }
    }
    metric_identity();
}
type Mat = [[i64; 2]; 2];
fn tr(x: Mat) -> Mat {
    [[x[0][0], x[1][0]], [x[0][1], x[1][1]]]
}
fn mul(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][0] * b[0][j] + a[i][1] * b[1][j]))
}
fn add(a: Mat, b: Mat) -> Mat {
    std::array::from_fn(|i| std::array::from_fn(|j| a[i][j] + b[i][j]))
}
fn form(g: Mat, dg: Mat, a: Mat) -> Mat {
    add(dg, add(mul(tr(a), g), mul(g, a)))
}
fn metric_identity() {
    // After treating E=exp(t) as an indeterminate (with E'=E), both sides have
    // degree <= 2 in t and <= 1 in E. Coefficients are integral, so this full
    // unisolvent grid proves the polynomial identity by exact integer arithmetic.
    let a = [[-1, 4], [0, -1]];
    let det = |x: Mat| x[0][0] * x[1][1] - x[0][1] * x[1][0];
    assert_eq!((a[0][0] + a[1][1], det(a)), (-2, 1)); // double eigenvalue -1
    let sym = [[-1, 2], [2, -1]];
    assert_eq!((sym[0][0] + sym[1][1], det(sym)), (-2, -3)); // eigenvalues +1,-3
    let ay = [[-1, 3], [0, -1]];
    for t in [0, 1, 2] {
        for e in [0, 1] {
            let change = [[1, t], [0, 1]];
            let g = [[e, 0], [0, 2]];
            let dg = [[e, 0], [0, 0]];
            let gy = mul(tr(change), mul(g, change));
            let dgy = [[e, (1 + t) * e], [(1 + t) * e, (t * t + 2 * t) * e]];
            assert_eq!(
                form(gy, dgy, ay),
                mul(tr(change), mul(form(g, dg, a), change))
            );
        }
    }
    let symmetric = add(a, tr(a));
    assert_eq!(symmetric.iter().flatten().sum::<i64>(), 4); // (1,1)/sqrt(2): d||y||²/dt=2
}

fn bench<const V: bool>(c: &[Job], parallel: bool) -> (u128, u128, u128) {
    let tick = Instant::now();
    let first = batch::<V>(c, parallel);
    black_box(&first);
    let first_ns = tick.elapsed().as_nanos();
    let mut times = [0u128; 7];
    for dt in &mut times {
        let start = Instant::now();
        black_box(batch::<V>(black_box(c), parallel));
        *dt = start.elapsed().as_nanos();
    }
    times.sort();
    (first_ns, times[3], times[0])
}
fn benchmark() {
    let base = jobs("physics");
    let start = Instant::now();
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let pool_ns = start.elapsed().as_nanos();
    println!("jobs\tthreads\tkernel\tfirst_batch_ns\tmedian_warm_ns\tmin_warm_ns\tpool_build_ns");
    for reps in [1, 18] {
        let cases: Vec<_> = base
            .iter()
            .cycle()
            .copied()
            .take(reps * base.len())
            .collect();
        for (name, n, ns) in [
            ("scalar", 1, bench::<false>(&cases, false)),
            ("native", 1, bench::<true>(&cases, false)),
            ("native", 4, pool.install(|| bench::<true>(&cases, true))),
        ] {
            println!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}",
                cases.len(),
                n,
                name,
                ns.0,
                ns.1,
                ns.2,
                if n == 4 { pool_ns } else { 0 }
            );
        }
    }
}
fn cold() {
    println!("jobs\tthreads\tfresh_process_ns");
    for threads in [1, 4] {
        for _ in 0..5 {
            let start = Instant::now();
            let status = std::process::Command::new(std::env::current_exe().unwrap())
                .env("RAYON_NUM_THREADS", threads.to_string())
                .arg("physics")
                .stdout(std::process::Stdio::null())
                .status()
                .unwrap();
            assert!(status.success());
            println!("9\t{threads}\t{}", start.elapsed().as_nanos());
        }
    }
}
fn main() {
    let mut args = std::env::args().skip(1);
    let mode = args.next().unwrap_or_else(|| "check".into());
    match mode.as_str() {
        "physics" | "sampling" => {
            let c = jobs(&mode);
            let r = batch::<true>(&c, true);
            validate(&c, &r);
            if mode == "sampling" {
                for a in r.windows(2) {
                    assert!(a[1].budget < a[0].budget);
                    assert_eq!(a[1].acc, a[0].acc);
                }
            }
            let text = records(&mode, &c, &r);
            if let Some(path) = args.next() {
                std::fs::write(path, text).expect("write records");
            } else {
                print!("{text}");
            }
        }
        "check" => {
            controls();
            println!("native checks passed");
        }
        "metric" => {
            metric_identity();
            println!("exact integral-coefficient congruence verified; initial norm-squared derivative = 2");
        }
        "bench" => benchmark(),
        "cold" => cold(),
        _ => panic!("expected check, physics, sampling, metric, or bench"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::cell::Cell;
    thread_local! {static CALLS:Cell<u64>=const {Cell::new(0)};}
    struct CountAlloc;
    unsafe impl GlobalAlloc for CountAlloc {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            let _ = CALLS.try_with(|v| v.set(v.get() + 1));
            System.alloc(layout)
        }
        unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
            System.dealloc(ptr, layout);
        }
    }
    #[global_allocator]
    static ALLOC: CountAlloc = CountAlloc;

    #[test]
    fn full_operator_and_work_controls() {
        controls();
        for method in [Method::Rk4, Method::Sdirk2] {
            let before = CALLS.with(Cell::get);
            let result = integrate::<true>(BLOCKS[1], method, INITIAL, INITIAL, 1e-7, 25);
            let after = CALLS.with(Cell::get);
            assert_eq!(before, after, "allocations inside full finite segment");
            assert!(result.unwrap().error < 15e-7);
        }
    }
}
