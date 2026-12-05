//! Opt-in finite Mode A Bianchi I experiment. Run from the BASS checkout with
//! cargo run --release --locked --manifest-path _rustcore/Cargo.toml --example x01_native_poly
use bianchi_rustcore::kinetic::{
    collide_exact::Kernel, qevolve::QState, radial::Tail, sphere::SphereGrid,
};
use bianchi_rustcore::ode::imex::{Control, Tableau};
use std::cell::Cell;
use std::f64::consts::PI;

const WINDOW: f64 = 0.1; // e-folds
const WINDOWS: usize = 12;
const GOAL_BUDGET: f64 = 1e-4; // absolute, dimensionless
const STATE_BUDGET: f64 = 3e-4; // max packed-state error / max(1, |reference_i|)

#[derive(Clone, Copy, Debug, PartialEq)]
enum Route {
    Ars,
    Ark,
    Adaptive,
}

fn choose(previous: Route, opacity: f64) -> Route {
    if opacity >= 2.5 {
        Route::Ark
    } else if opacity <= 1.5 {
        Route::Ars
    } else {
        previous
    }
}

fn initial(sph: &SphereGrid) -> QState {
    let s = 0.02;
    let brightness = 3.0 * (1.0 - s * s) / (4.0 * PI);
    QState {
        s6: [s, s, -2.0 * s, 0.0, 0.0, 0.0],
        n6: [0.0; 6],
        a3: [0.0; 3],
        ln_h: 0.0,
        m: [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
        lg: vec![brightness.ln(); sph.len()],
        rot: [0.0; 3],
        residual: true,
        jac_min: 1.0,
        n_p: 0,
        rad: None,
        tail: Tail::Wien,
        k_rad: 8,
        v_b: None,
    }
}

struct Run {
    state: Vec<f64>,
    goal: [f64; 4],
    accepted: usize,
    rejected: usize,
    calls: usize,
    probes: usize,
    ars: usize,
    ark: usize,
    switches: usize,
    gauss: f64,
}

fn run(nu0: f64, angular: usize, tol: f64, route: Route) -> Run {
    let sph = SphereGrid::new(angular, 2 * angular);
    let mut q = initial(&sph);
    let mut previous = Route::Ars;
    let (ars, ark) = (Tableau::ars222(), Tableau::ark324());
    let ctrl = Control {
        rtol: tol,
        atol: 1e-3 * tol,
        h_init: 0.005,
        h_max: WINDOW,
        ..Control::default()
    };
    let rate = |t: f64, _: f64| nu0 * (-t).exp(); // per e-fold, shared by all routes
    let calls = Cell::new(0);
    let counted_rate = |t, lnh| {
        calls.set(calls.get() + 1);
        rate(t, lnh)
    };
    let mut h = 0.0;
    let mut out = Run {
        state: vec![],
        goal: [0.0; 4],
        accepted: 0,
        rejected: 0,
        calls: 0,
        probes: 0,
        ars: 0,
        ark: 0,
        switches: 0,
        gauss: 0.0,
    };
    for k in 0..WINDOWS {
        let t0 = k as f64 * WINDOW;
        let selected = if route == Route::Adaptive {
            out.probes += 1;
            choose(previous, WINDOW * rate(t0, q.ln_h))
        } else {
            route
        };
        if k > 0 && selected != previous {
            out.switches += 1;
        }
        let tableau = match selected {
            Route::Ars => {
                out.ars += 1;
                &ars
            }
            Route::Ark => {
                out.ark += 1;
                &ark
            }
            Route::Adaptive => unreachable!(),
        };
        let stats = q
            .evolve_imex(
                &sph,
                t0,
                (k + 1) as f64 * WINDOW,
                &counted_rate,
                Kernel::Thomson,
                tableau,
                &ctrl,
                &mut h,
            )
            .expect("native IMEX step");
        out.accepted += stats.accepted;
        out.rejected += stats.rejected;
        let residual = q.gauss_residual(&sph);
        assert!(residual.is_finite());
        out.gauss = out.gauss.max(residual.abs());
        previous = selected;
    }
    let (omega, pi, _) = q.sources(&sph);
    out.goal = [-0.5 * q.s6[2], omega, pi[2], q.ln_h];
    out.state = q.pack();
    assert!(out
        .state
        .iter()
        .chain(out.goal.iter())
        .all(|x| x.is_finite()));
    out.calls = calls.get();
    out
}

fn error(a: &[f64], b: &[f64], scaled: bool) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(x, y)| (x - y).abs() / if scaled { y.abs().max(1.0) } else { 1.0 })
        .fold(0.0, f64::max)
}

fn main() {
    println!("nu0\tntheta\trtol\troute\tars_windows\tark_windows\tswitches\taccepted\trejected\trate_calls\tselector_calls\tgoal_error\tstate_error\tmax_gauss\tshear\tomega\tpi_zz\tln_h");
    for nu0 in [4.0, 35.0, 200.0] {
        let reference = run(nu0, 8, 1e-10, Route::Ark);
        let low_grid = run(nu0, 6, 1e-10, Route::Ark);
        let high_grid = run(nu0, 10, 1e-10, Route::Ark);
        let show = |grid: usize, tol: f64, route: &str, x: &Run, full: bool| {
            let goal = error(&x.goal, &reference.goal, false);
            let state = if full {
                error(&x.state, &reference.state, true)
            } else {
                f64::NAN
            };
            println!("{nu0}\t{grid}\t{tol:e}\t{route}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{goal:e}\t{state:e}\t{:e}\t{:e}\t{:e}\t{:e}\t{:e}",
                     x.ars,x.ark,x.switches,x.accepted,x.rejected,x.calls,x.probes,x.gauss,
                     x.goal[0],x.goal[1],x.goal[2],x.goal[3]);
            goal <= GOAL_BUDGET && (!full || state <= STATE_BUDGET)
        };
        assert!(show(6, 1e-10, "angular", &low_grid, false));
        assert!(show(10, 1e-10, "angular", &high_grid, false));
        assert!(show(8, 1e-10, "reference", &reference, true));
        if nu0 == 4.0 {
            // Coarse temporal tolerance fails the physical goal budget on this input.
            let coarse = run(nu0, 8, 1e-5, Route::Adaptive);
            assert!(!show(8, 1e-5, "coarse_miss", &coarse, true));
        }
        for tol in [1e-8, 1e-9] {
            let adaptive = run(nu0, 8, tol, Route::Adaptive);
            assert!(show(8, tol, "adaptive", &adaptive, true));
            let expected = if nu0 == 4.0 {
                (12, 0, 0)
            } else if nu0 == 35.0 {
                (3, 9, 1)
            } else {
                (0, 12, 0)
            };
            assert_eq!((adaptive.ars, adaptive.ark, adaptive.switches), expected);
            for (route, label) in [(Route::Ars, "ars"), (Route::Ark, "ark")] {
                let twin = run(nu0, 8, tol, route);
                assert!(show(8, tol, label, &twin, true));
                assert!(error(&adaptive.goal, &twin.goal, false) <= GOAL_BUDGET);
                assert!(error(&adaptive.state, &twin.state, true) <= STATE_BUDGET);
            }
        }
    }
}
