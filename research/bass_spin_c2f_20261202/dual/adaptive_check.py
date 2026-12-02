"""Exercise public adaptive Q driver on both full and grey native states.

This script runs with RF01 or a current compatible development wheel. The Rust
integration regression exercises the changed collision source at its own build SHA.
"""
import json
import numpy as np
from bianchi.q import adaptive, modeb, fast, sphere, coupled


class Rates:
    def sample_at(self, t):
        # Smooth signed time dependence on a nonzero-origin interval, nu >= 0.
        return np.ascontiguousarray(3+18*(np.asarray(t)-.7)), 0.


def check(spectral):
    sph = sphere.sphere(8,8)
    sig = .16*np.diag([1.,1.,-2.])
    b = modeb.planck_state(sph, n_p=64, lnq_min=-7, lnq_max=4.5, Sigma=sig)
    b.lnH = .5*(b.moments()[0]-np.log(3*(1-.16**2)))
    st = b if spectral else coupled.QState(sph,sig,np.zeros((3,3)),np.zeros(3),lnH=b.lnH,lG=b.ln_ghat())
    start,end = .7,.86
    rates = Rates()
    advance = modeb.evolve if spectral else fast.evolve
    diag = modeb.diagnostics if spectral else fast.diagnostics
    initial = st.pack().copy()

    class ReferenceSchedule:
        def sample(self,step,count):
            return rates.sample_at(start+np.arange(count+1)*step)

    from copy import copy
    ref,_ = advance(copy(st),(end-start)/512,512,sched=ReferenceSchedule())
    def obs(x):
        d = diag(x)
        return np.array([x.S6[0],x.lnH,d['Omega'],d['Pi6'][2]])
    rows = []
    for tol in [3e-4,3e-5,3e-6]:
        got, counters = adaptive.evolve(st, (start,end), .16, rtol=tol,atol=tol/10,schedule=rates)
        err = float(np.max(np.abs(obs(got)-obs(ref))))
        rows.append(dict(tol=tol, **counters, obs=obs(got).tolist(), difference_to_512=err))
    try:
        adaptive.evolve(st,(start,end),.16,rtol=0,atol=1e-15,nu=3.,max_trials=1)
    except RuntimeError:
        pass
    else:
        raise AssertionError("trial cap did not report exhaustion")
    if not np.array_equal(initial,st.pack()):
        raise AssertionError("trial mutated source state")
    if rows[-1]["rejected"]==0 or rows[-1]["difference_to_512"]>=rows[0]["difference_to_512"]:
        raise AssertionError(rows)
    return rows


if __name__ == "__main__":
    print(json.dumps({"full_f":check(True),"grey":check(False)},indent=2,allow_nan=False))
