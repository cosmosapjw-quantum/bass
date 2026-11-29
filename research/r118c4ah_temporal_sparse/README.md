# R118-C4AH — source time refinement and positive path compression

Date2026-11-30 KST. BASS original node R118-C2F-SOURCE-STATE-CALIBRATED-LIVE-RESONANCE-EVOLUTION-01 advances with new numerical and mathematical evidence. Its status remains PARTIAL_ADVANCE_NOT_ADMITTED; original criteria and completed-node count are unchanged.

## Fixed-source time refinement

The exact C4AF source/exterior interval values and C4Y accepted geometry were reused. Each original interval is split into q=1,2,4 with source values held at their original owner interval and geometry evaluated at the new midpoint. This separates integrator timing error from input-source resolution. Eight full scalar runs completed: two frequency grids times three subdivision levels, plus two compressed-graph controls.

The ledger convention is explicit: collision_eV_H is Delta E_gamma,coll=scale*h*dnu/e times the summed x-weighted photon collision increment. Positive values mean photon energy gain. A closed local collision gives the opposite gas increment; these positive numbers are not positive gas heating. Other source/boundary/redshift terms are separately recorded.

| Grid | q1 Delta E_gamma,coll (eV/H) | q2 | q4 |
|---|---|---|---|
| n4,141 nodes |3.890614689359568e-7|3.890581719879105e-7|3.890565162759413e-7|
| n8,281 nodes |3.936833640977606e-7|3.936799648060792e-7|3.9367825803239715e-7|

At n8 the q2-to-q4 relative change is4.33545324699812e-6 and successive difference ratio1.9916475846410246, consistent with first-order backward Euler. At q4 the n4/n8 difference is1.1739895872216351%. For this collision-energy observable, frequency dependence is larger than the measured time change. Full-state q2/q4 relative difference6.717738727696574e-4 is separately retained. The original source-history and physical closure errors are not estimated by these refinements.

q1 entire state and ledger arrays match C4AG exactly. All8 runs maintain positive full stocks; gross number/energy residual maxima1.6758531484113956e-13 /9.635774330163151e-9. All72 source-component integral comparisons across q1/2/4 agree exactly under compensated sums. Eighteen70-digit scalar damping controls verify the stable expm1 source increment used to interpret temporal errors.

## Separate research: conservative positive path compression

For each removed long edge with positive conductance c_ij, replace it by the increasing-node path with conductance c_ij*(x_j-x_i)/(x_(k+1)-x_k). The increment D_e is positive semidefinite and annihilates1 andx. Therefore, using the inherited weak-source form S and event graph L,
S <= L <= L_sparse <= L_chain, and L_sparse*x=L*x.

If every replacement path stays within one connected component, D annihilates ker(L). The real-arithmetic sufficient bound tr(L^+ D)<=epsilon gives L_sparse<=(1+epsilon)L. R5 contains the full derivation; parent Wolfram and code reviews are preserved. The current implementation accepts connected graphs and refuses disconnected inputs. It can add nearest-neighbor links, so the output is not necessarily a strict subgraph.

All17 preserved source matrices at3 budgets were checked numerically. Maximum energy-row relative defect1.9473688169466332e-16. Native n8 snapshot epsilon.01 gives29044->21088 edges with measured generalized inflation.00025124330659847616. For the actual prescribed-source n8,q2 trajectory, epsilon.01 changes collision energy3.9358798400023165e-8 relative and state3.8644248626623035e-8; epsilon.1 changes energy8.546574160088447e-7. Those physical comparisons are measured separately from the all-vector form inequality.

Two numerical failures were resolved: raw eigensolves lost small positive modes across degree ranges~2.17e38; degree normalization gave condition~3.66. Signed prefix-flow cancellation then created large spurious tail effects despite a tiny global energy-row residual; direct positive path accumulation fixed it. Both failure logs remain. Floating resistance/eigenvalue checks are numerical evidence, not outward interval certificates.

## Donor and shared work

VigilODE directed accumulation and damped-moment methodology were read at pinned commit efcad405a62f8cdd6b4ca8afb84e2f3ea296cf76. BASS adopts stable control evaluation and conservative computed-cost accumulation; the full VigilODE integrator is not inserted here. The degree-normalized graph construction is derived in this work. REC's separate C4AH thermal/history lane uses the unchanged BASS event graph and is referenced by coordinator/CYCLE_SUMMARY.md at REC C9 commit22c1f671d2b9d92687ea179abf055deb48da0455. Its explicit kinetic-energy closure and remaining physical provider obligation are distinct from these prescribed-source runs. Shared evidence is not counted as an independent second experiment.

## Reproduce

From the BASS root with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1:
- python3 research/r118c4ah_temporal_sparse/run.py C6
- python3 research/r118c4ah_temporal_sparse/verify.py C6
- python3 research/r118c4ah_temporal_sparse/run.py C7
- python3 research/r118c4ah_temporal_sparse/verify.py C7
- python3 research/r118c4ah_temporal_sparse/run.py C8
- python3 research/r118c4ah_temporal_sparse/verify.py C8
- python3 research/r118c4ah_temporal_sparse/source_contract.py

Inputs/code/executions/results are bound in INPUT_ID.json, ADAPTER.json, EXECUTIONS_C6/C7/C8.json, SPARSE.json and VERIFY_C8.json. SCRIPT_PROVENANCE.json distinguishes the original51-case generating code from C9's guard-only update; the original artifact hash remains historical evidence. Original stage receipts are stored externally and included through C9 in PUSH_RECEIPTS.json; final C10 receipt is generated after publication.

## Remaining original-node work

Resolve frequency-grid convergence beyond n8 and couple physically owned source/material/exterior updates with the calibrated line operator. The REC mean-kinetic closure is a model with a separately unresolved microscopic energy provider. Full polarization and production-native adoption require their original validations. The selected20-stage cycle closes here; no next cycle is started.

## Preservation

The coordinator's57-stage verified checkpoint and orchestration archive are copied with SHA256 bindings. REI temporary outputs and byte-identical old backup duplicates were cleaned by root after preservation checks. REC cleanup was safely held pending C10 publication of unique coefficients; no REC deletion is claimed in this checkpoint. Final60-stage receipt and actual post-C10 cleanup are preserved externally by root. This BASS worktree has no stale prune candidate and no additional temporary output to delete.
