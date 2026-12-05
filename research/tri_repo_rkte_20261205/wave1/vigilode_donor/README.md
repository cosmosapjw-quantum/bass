# Finite donor calibration on two anisotropically attenuated bins

This isolated example consumes VigilODE at commit `2b479928d24ef4cff9a3bb325191af7ab9140618` (release-prep 2026-12-05).
From this directory run `bash replay.sh /absolute/path/to/that/worktree`.
For the workstation used for the receipt the path is `/home/cosmosapjw/worktrees/vigilode-release-prep-20261205`.
Rust/Cargo 1.94.1, offline cached crates, Linux x86_64. The runner builds in temporary space. A pre-existing user-provided CARGO_TARGET_DIR can be used for build reuse. The build can emit donor warnings.

With a fixed time unit T, dimensionless time tau=t/T runs from zero to one. Set h1=0.2, h2=0.8, initial y=(1,0.2). Exchange rate kappa and attenuations h_i are dimensionless physical rates multiplied by T. The common full two-bin model is

    dy_i/dtau = -h_i y_i + kappa (y_j-y_i).

The symmetric exchange cancels from the time derivative of the total. Comparing preparations (1,.2) and (.2,1) gives the same total 1.2 and initial derivatives -.36 and -.84. Thus that total cannot predict its own evolution across all positive preparations. This elementary observable-sufficiency test is the linear-ODE analogue of Prop. V.1 in QF–QK (2026-12-03, pp. 26–27, report SHA256 13086d58396705d523cc8aaa0f496471659c210bba5f1619db2b2c06cf1df78c).

The independent oracle diagonalizes A. Its eigenvalues are -0.5-kappa ± hypot(kappa,.3). For the slow eigenvalue the product-over-fast formula avoids subtracting two large terms. The code evaluates exp(A tau)y(0) using the two projectors. Every committed switching output and a DOPRI5 run sampled at exactly the same times are compared with an absolute error bound of 1e-7. Both solves use rtol=1e-8, atol=1e-11 and h0=1e-4. The dense exact Jacobian and autonomy are declared. The numerical route uses `SwitchingConfig::adaptive_evidence(DerivativeFallback::ProvidedOnly)` and `SwitchingSolver::solve`, an opt-in adapter marked ImplementedUnqualified by this donor release. It uses the fixed two-bin RHS in every segment. The program checks completion, complete switching accounting, equality of grids and finite analytic error against both solvers.

The κ=10 case shows the cost of unsuccessful implicit pilots. At κ=1000 the adaptive method executes one switch with fewer RHS evaluations and additional linear solves. This example measures callback and solve counts. Calibration of runtime, physical microphysics, angular/frequency truncation and the project DAG nodes requires the corresponding owner-level inputs and tests.
