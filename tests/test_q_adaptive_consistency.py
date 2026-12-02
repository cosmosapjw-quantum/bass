"""Checks of native Model entry points on the same geometry and mass shell."""
import numpy as np
import pytest

from bianchi.q import fast, modeb
from bianchi.q.model import Collision, Grid, Model, run_adaptive
from bianchi.q.rate import Cosmology
from bianchi.thermo.history_api import SahaHistory


@pytest.mark.parametrize("kind", ["I", "II", "V"])
@pytest.mark.parametrize("logh", [-.5, 0., 1.])
def test_grid_choice_preserves_gauss_energy_and_blackbody_temperature(kind, logh):
    grey = Model(type=kind, grid=Grid(12,16,0), lnH=logh).build()
    full = Model(type=kind, grid=Grid(12,16,64), lnH=logh).build()
    ga = fast.diagnostics(grey)
    fa = modeb.diagnostics(full)
    assert abs(ga["Omega"]-fa["Omega"]) < 5e-14
    assert abs(fa["gauss"]) < 5e-14
    lnf = full.lnf.reshape(-1,full.n_p)[0]
    temperature = full.q()/np.logaddexp(0.,-lnf)
    assert np.ptp(temperature)/temperature.mean() < 1e-12


@pytest.mark.parametrize("radial", [0,64])
def test_registered_model_schedule_and_absolute_clock(radial):
    m = Model(grid=Grid(8,8,radial), lnH=0., tau_span=(.35,.38),
              collision=Collision.thomson(SahaHistory(),rate_mode="model"),
              cosmology=Cosmology(z0=600.),lane="internal")
    scheduled, counts = run_adaptive(m,.01,atol=2e-7,rtol=3e-5,max_step=.015)
    # Cross-check against the existing full-history path with the original sample API.
    from bianchi.q.model import run
    m.nsteps = 100
    fixed,_,_ = run(m)
    assert counts["accepted"] >= 2
    assert np.max(np.abs(scheduled.S6-fixed.S6)) < 3e-5
    assert abs(scheduled.lnH-fixed.lnH) < 3e-5
    a,h = m.schedule().sample(.03/100,100)
    b,h2 = m.schedule().sample_at(.35+(.03/100)*np.arange(101))
    np.testing.assert_array_equal(a,b)
    assert h==h2

def test_backward_path_damping_requires_positive_opt_in():
    m = Model(grid=Grid(8,8,0),tau_span=(.2,.19),collision=Collision.thomson(nu=3.))
    with pytest.raises(ValueError,match="backward_path_damping"):
        run_adaptive(m,.01)
    _,counts = run_adaptive(m,.01,backward_path_damping=True)
    assert counts["accepted"] >= 1
    m.collision = Collision.none()
    _,counts = run_adaptive(m,.01)
    assert counts["accepted"] >= 1
