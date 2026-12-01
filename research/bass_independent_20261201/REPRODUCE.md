# Reproduction
Run in this directory inside a worktree containing the pinned BASS parent, with local REC worktree at the path recorded in BASELINE.json. Existing donor data and source cache hashes are mandatory for verify_results.py. No network needed for the numerical lanes after inputs installed. Outputs overwrite same-name results: use a separate research copy/worktree when preserving these receipts. The existing source_survey.py discovers public HEAD at execution time; do not run it in place to reproduce the pinned manifest. To reconstruct the old cache, fetch each UPSTREAM.json repo/path at its exact recorded commit and check SHA-256.

    export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
    python -B classical.py
    python -B tight_switch.py
    python -B camb_comparator.py
    python -B bianchi_fv.py
    ../../.venv/bin/python -B lie_transport.py
    python -B sky_covariance.py
    python -B graph_live.py BB canonical
    python -B graph_live.py BC canonical
    python -B graph_live.py BB finite20
    python -B graph_live.py BC finite20
    python -B verify_results.py

Existing regression command executed at repository root:

    .venv/bin/python -B -m pytest -q -p no:cacheprovider tests/test_p_polarization.py tests/test_q2_characteristics.py

Environment: system Python had NumPy/SciPy and installed CAMB 2.0.5; JAX was unavailable there. Existing BASS .venv was used for Lie Python reference comparison; targeted regression detects installed Rust extension ABI mismatch. No dependency installation done. Do not bypass native compatibility guards. Backup is a scoped research subtree, not standalone copy of the large parent repository, REC donor, external source cache or virtual environment.
