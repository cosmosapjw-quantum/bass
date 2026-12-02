# R163 Questions for the user

Each question names the default used until it is answered. Answers change the roadmap, not
Volume IX's equations.

Q1. Physics scope. Which regime should the nonlinear solver serve first?
(T1) low-l sky and superhorizon FLRW departure on Bianchi backgrounds (local x_C fields);
(T2) strongly inhomogeneous models (G2 waves, spikes, voids) at map level;
(T3) error bounds for the linear FBC families;
(T4) late-time lensing and integrated effects (needs a structure-formation model).
Default: T1 + T3, with T2 as the G2 test bed; T4 deferred.

Q2. Slicing. CMC (uniform expansion, elliptic lapse, no time gauge) as production gauge with the
fixed background lapse as verification twin? Default: yes.

Q3. Domains. Compact quotients for I, II, VI0, VII0, IX and causal windows (bounded domain with
boundary data from the linear solution) for VIII and class B? Default: yes.

Q4. Dark matter. Single-stream dust fluid with a shell-crossing stop, or Vlasov / particles?
Default: dust fluid; Vlasov only if T4 is chosen.

Q5. Statistics. C_l from ensembles of nonlinear realizations (costly), deterministic map-level
predictions for given initial data, or Picard statistics (one-loop corrections)? Default: ensembles
at low resolution for T1, Picard statistics for T3.

Q6. Hardware and targets. First implementation on one 8 GB GPU implies 3+1 up to about 128^3 and
l up to about 50–100 for the nonlinear sky; l = 2500 stays with the linear families plus Picard
corrections. Is a cluster available, and what runtime budget applies to the nonlinear solver (the
FBC ratio of 10 against CAMB was set for the linear solver)? Default: 8 GB, no runtime ratio.

Q7. Contract placement. Third solver family "N" inside the Full Boltzmann contract, or a separate
nonlinear contract that uses families H and Q for verification? Default: separate contract,
proposals P1–P4 of ROADMAP.md held until answered.

## Answers recorded (2 December 2026, 19:06 KST)

- Dropbox: upload the Volume IX source and the check scripts to both dossier locations; PDF
  upload allowed (the Dropbox connector creates UTF-8 text files only, so the PDF goes by hand).
- Q6 (hardware and targets): CPU only, with classical optimization. No hard-coded bound on the
  multipole order or on the sky multipole; L_max is decided later and adaptively from the
  difference with the existing direction-grid (non-hierarchy) solver. The 8 GB accelerator figures
  are withdrawn. Runtime budget: still open.
- New: VigilODE, the user's stiff/oscillatory ODE solver, is to be used actively in addition to IMEX
  (Vol IX Addendum A.4).

Q1–Q5 and Q7 remain open with their defaults. Still open from Q6: the runtime budget.
