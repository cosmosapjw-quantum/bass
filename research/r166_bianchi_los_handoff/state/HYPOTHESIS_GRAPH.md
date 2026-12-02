# R166 hypothesis graph

Decisions: PROMOTE, HOLD, REJECT, REOPEN. Review was by the author with numerical checks; no
independent reviewer ran (no subagents without a user request).

| node | statement | depends on | decision | kill criterion |
|---|---|---|---|---|
| LOS1 | the LoS integral on every Bianchi type, any tilt and observer, is the invariant Duhamel form along characteristics, with frames entering only at scatterer and observer | E31, E32 | PROMOTE | an evaluator disagreement above truncation error (VN31, VN34) |
| LOS2 | generalized radial functions = adjoint propagator on the source subspace; evaluable by the ray map | E34, E35 | PROMOTE | FLRW limit fails (VN32) or H and Q differ (VN31, VN36) |
| LOS3 | one ray map per background and observer serves every perturbation label | E36 | PROMOTE | a label-dependent characteristic found |
| LOS3-alt | the FLRW source set l <= 2 suffices on anisotropic backgrounds | - | REJECT | L1-L2 (c): 1.5e-1 miss |
| LOS4 | class B ray side carries the twist Delta^(1/2) | E43, S12 | HOLD | FBC row LOS-B |
| LOS5 | polarized LoS with screen angle and boosted polarized Thomson source on tilted backgrounds | E43, S11 | HOLD | FBC rows LOS-P1, LOS-P2 |
| LOS6 | bolometric temperature T_bol = T_cmb (J/J0)^(1/4) is the reported temperature | E40 | HOLD (user question Q16) | user chooses a thermodynamic temperature at a frequency |
| V1 | VigilODE fixed-method RODAS5P is an allowed integrator and twin for H and Q (AP-F5 respected) | E42, S13 | PROMOTE (as allowed numerics and twin) | VG1-VG4 fail |
| V1-alt | VigilODE Auto selection in products | - | HOLD (user question Q14) | AP-F5 stays as written |
