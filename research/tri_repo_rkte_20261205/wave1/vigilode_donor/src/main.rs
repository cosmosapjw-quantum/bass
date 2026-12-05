use vigilode::{
    Atol, DerivativeFallback, Dopri5, Jacobian, Options, Problem, SwitchingConfig, SwitchingSolver,
};
fn main() {
    // tau=t/T, H1*T=0.2, H2*T=0.8. Equal-weight two-bin exchange, dimensionless optical rate k.
    let options = Options {
        atol: Atol::Scalar(1e-11),
        rtol: 1e-8,
        h0: 1e-4,
        max_steps: 100000,
        ..Default::default()
    };
    let config = SwitchingConfig::adaptive_evidence(DerivativeFallback::ProvidedOnly);
    for k in [0.01_f64, 10., 1000.] {
        let p = Problem::new(2, move |_, y, out| {
            out[0] = -0.2 * y[0] + k * (y[1] - y[0]);
            out[1] = -0.8 * y[1] + k * (y[0] - y[1]);
            Ok(())
        })
        .jacobian(Jacobian::dense(move |_, _, out| {
            out.copy_from_slice(&[-0.2 - k, k, k, -0.8 - k]);
            Ok(())
        }))
        .autonomous();
        let sol = SwitchingSolver::solve(&p, (0., 1.), &[1., 0.2], &options, &config).unwrap();
        let d = k.hypot(0.3);
        let center = -0.5 - k;
        // Rationalize slow eigenvalue to avoid subtraction of O(k) terms for stiff k.
        let slow = -(k + 0.16) / (0.5 + k + d);
        let fast = center - d;
        let q = [0.3 + 0.2 * k, k - 0.06];
        let explicit = Dopri5::solve_observed(&p, (0., 1.), &[1., 0.2], &options, &sol.t).unwrap();
        assert!(sol.t.len() >= 2 && sol.t.len() == sol.y.len());
        assert_eq!(sol.t, explicit.t);
        assert_eq!(explicit.t.len(), explicit.y.len());
        let mut explicit_err: f64 = 0.;
        let mut err: f64 = 0.;
        for ((&time, state), explicit_state) in
            sol.t.iter().zip(sol.y.iter()).zip(explicit.y.iter())
        {
            let s = (slow * time).exp();
            let f = (fast * time).exp();
            for i in 0..2 {
                let truth = 0.5 * (s + f) * [1., 0.2][i] + 0.5 * (s - f) * q[i] / d;
                assert!(truth.is_finite() && state[i].is_finite() && explicit_state[i].is_finite());
                err = err.max((truth - state[i]).abs());
                explicit_err = explicit_err.max((truth - explicit_state[i]).abs());
            }
        }
        println!(
            "k={} success={} switches={} rhs={} jac={} solves={} attempts={} complete={} final={:?} max_abs_all_committed={:.12e}",
            k,
            sol.success,
            sol.stats.switches,
            sol.stats.rhs_calls,
            sol.stats.jacobian_builds,
            sol.stats.linear_solves,
            sol.stats.attempts,
            sol.stats.accounting_complete,
            sol.final_state,
            err
        );
        println!(
            "explicit k={} rhs={} attempts={} max_abs_same_grid={:.12e}",
            k, explicit.stats.counters.rhs_calls, explicit.stats.attempts, explicit_err
        );
        assert!(explicit.success && explicit_err < 1e-7 && explicit.final_time == 1.);
        assert!(sol.success && sol.stats.accounting_complete && err < 1e-7 && sol.final_time == 1.);
    }
}
