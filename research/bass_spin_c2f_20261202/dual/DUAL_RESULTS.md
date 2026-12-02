# BASS hierarchy and full distribution comparison

Three independently represented states are used: the original massless PSTF coefficient RHS, the native comoving angular brightness (Q Mode A) and the native distribution over direction and momentum (Q Mode B). See the main cycle report for the independent spin receiver and source-family quadrature.

## Common physical problem

In a non-tilted, axially symmetric Bianchi I tetrad, take Sigma=diag(s,s,-2s), zero curvature, massless photons and initially isotropic radiation. Time is log a; a rate nu=c sigma_T n_e/H is dimensionless. Thomson here is unpolarized and elastic in the cold electron frame. For the prescribed unit e-fold problem the compared observables are a^4 rho/rho_initial and a^4 pi_zz/rho_initial. For coupled gravity the measured vector is (Sigma_xx, change in ln H, Omega, Pi_zz), with Pi_zz=pi_zz/H^2 in native units. Both field and distribution participate in the coupled run. No history from REC/REI is spliced into these isolated controls.

In the collisionless tracer problem g=[exp(2s)(1-mu^2)+exp(-4s)mu^2]^(-1/2), with mu measured in the observer frame. Brightness is g^4. Hence at s=0 the derivative of the normalized stress is 16/15. Constant optical rate changes this derivative to (16/15)[1-exp(-0.9 nu)]/(0.9 nu). The 0.9 coefficient is specific to an unpolarized Thomson quadrupole, not a polarization eigenvalue. The PSTF calculation projects the original repository coefficient RHS onto its invariant even, zonal subspace. No expansion in s is made. The coupled reduction was also evaluated against the original full packed geometric RHS (GEOMETRY_FINAL.json, rhs_check).

At s=.25, nu=0, the maximum two-observable discrepancy between the adaptive brightness Q and PSTF trajectories drops from 0.01231 at L=2 to 7.71e-8 at L=10. The latter is comparable to the Q error against the exact redshift sky. At s=.25, nu=2, Q tolerance refinement against L=10 is recorded in RESULTS.json. Holding angular resolution fixed and reducing the time tolerance reduces the temporal discrepancy without any collision-era switch.

## Two implementation errors

1. The high-level fixed-H Model initialized Mode A on its Gauss surface but initialized Mode B at a fixed unit temperature. Originally changing only n_p from zero to 64 gave Omega=0.99 versus 27.20174973704671, with the second Gauss residual 26.211749737046713 for the default type I geometry. The corrected Model solves monotonically for the Planck temperature using the actual positive radial quadrature. This preserves the supplied H, geometry and blackbody form. Explicit independent spectra remain available with modeb.planck_state. Tests cover three H values, three Bianchi types and an actual model-clock electron history.

2. The full-f scattering step transported an entire spectrum through two radial interpolations at every collision. Within the elastic kernel the common origin in log rest-frame momentum is arbitrary. Centering it minimizes the largest directional shift. Transform back the log collision increment (after-minus-before on the common momentum grid), which tends to zero with the optical step; add it to the original log occupancy. The adopted tail extension is linear in the input log values, so the same extension also acts on the increment. No frequency-changing collision operator is assumed. BEFORE_RUST.log and BEFORE_INCREMENT.log record failing regressions. AFTER_FINAL_RUST.log is the final corrected Rust kernel. At a 1e-14 optical step the pre-increment max change of log occupancy on .01<p<3 was 1.990e-6; it is 5.77e-15 after repair. In a finite-tilt scattering cell the max log-occupancy discrepancy under a global momentum rescaling is 8.53e-14. In the isotropic 32-step expanding Planck test number drift fell from 9.20e-7 to zero at the printed precision; max log-occupancy change is 1.11e-15.

In the self-gravitating test with s_initial=.25, nu=2 over 0.3 e-fold, 32 by 8 angular nodes, 192 momenta and 128 native steps, the maximum four-component difference between full f and L=8 PSTF is 1.46918533e-07. The full-f photon number relative drift is 1.81564541e-10. Spectral, angular and temporal refinements are tabulated separately in GEOMETRY_FINAL.json. A finite quadrature is still used in the momentum integral.

## Adaptive solver entry point

Use bianchi.q.model.run_adaptive(model, initial_step, atol=..., rtol=..., max_step=...). It advances the identical native equations in Q Mode A or B. bianchi.q.adaptive.evolve also accepts a prebuilt state. The driver compares a full trial with two half trials on the packed geometry and log brightness or log occupation, commits only a successful fine state, and samples each trial schedule at absolute e-fold time. A rejected trial or exhausted budget preserves the caller's initial state. max_step can resolve external forcing; the local tolerance does not bound angular, momentum or global error. Backward paths with positive accumulated optical depth require the caller to explicitly request backward_path_damping=True. They do not invert a dissipative IVP.

Forward adaptive test on tau=0.70 to 0.86 and a smooth nonconstant rate, compared to 512 fixed steps on the same grid:

| Mode | relative tolerance | accepted | rejected | max observed difference |
|---|---:|---:|---:|---:|
| grey | 3.0e-04 | 3 | 1 | 1.21405e-04 |
| grey | 3.0e-05 | 7 | 2 | 2.62113e-05 |
| grey | 3.0e-06 | 14 | 2 | 5.44714e-06 |
| full_f | 3.0e-04 | 5 | 1 | 4.52340e-05 |
| full_f | 3.0e-05 | 12 | 2 | 8.54040e-06 |
| full_f | 3.0e-06 | 25 | 3 | 1.69878e-06 |

## Verification and replay

From a full checkout, install its Python dependencies and build the local extension with its _rustcore/pyproject.toml, using the documented development-native setting for a locally built extension. The exact baseline reference wheel (RF01) SHA-256 is c912ac94adef60b724af3ba892d7865d0148c77fa578be6c28ef021cce3b7482; its source-independent shared object SHA is stored in RESULTS.json. The final native source was rebuilt with the locked _rustcore manifest. All Python run outputs labelled FINAL used that build.

Final native shared-object SHA-256 on the recorded workstation: d099ec89ba97fccbfdb78ec2f6b8af41a591fa323332ab935410a22cd15425a1. Scientific reproduction compares the dimensionless outputs within numerical precision.

```sh
cargo test --release --locked --manifest-path _rustcore/Cargo.toml --test modeb_frequency_frame -- --nocapture
python -m pytest -q tests/test_q_adaptive_consistency.py tests/test_q19_history_wiring.py tests/test_q7b_modeb.py tests/test_q_modeb.py
D=research/bass_spin_c2f_20261202/dual
PYTHONPATH=. python "$D/paired_transport.py"
PYTHONPATH=. python "$D/coupled_spectrum.py"
PYTHONPATH=. python "$D/adaptive_check.py"
```

RESULTS.json, GEOMETRY.json and ADAPT_RF01.json use the original RF01 library. AFTER_RUST.log and ADAPT_CENTER_ONLY.json describe the interim centered-grid version. GEOMETRY_FINAL.json, ADAPT_FINAL.json, AFTER_FINAL_RUST.log and MODEL_FINAL_TESTS.log apply to the corrected source. There is no matched-work speed claim. These tests do not establish correlated spatial perturbations, arbitrary Bianchi/tilt transfer, thermal scattering or the joint dynamic REC–REI closure.
