"""Self-gravitating LRS Bianchi I comparison, PSTF / Q Mode A / full f (Mode B).

H and density are normalized as in BASS, Omega=rho/(3H^2).
q in the radial distribution is the dimensionless comoving momentum p*c/(k_B*T_initial).
Use the same Python environment and command layout as paired_transport.py.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp
from bianchi.matter import coupled_class_a as ca, pstf_coeff as pc
from bianchi.q import sphere, modeb, coupled, fast
from paired_transport import shear_matrix

END = .3
PI_SCALE = pc.from_ccoef(np.array([0.,0.,1.,0.,0.]), 2)[2,2]


def reduced_rhs(y, mat, rates):
    shear, logh = y[:2]
    j = y[2:]
    h2 = np.exp(2*logh)
    omega = j[0]/(3*h2)
    qdec = 2*shear**2 + omega
    ds = -(2-qdec)*shear - PI_SCALE*j[1]/(2*h2)
    dj = shear*(mat @ j) - (4+rates)*j
    return np.r_[ds, -(1+qdec), dj]


def rhs_reference(lmax):
    # Compare symmetry-reduced coefficients and Einstein RHS to actual full packed original RHS.
    s, logh = .18, .3
    chart = np.array([-s/2, np.sqrt(3)*s/2, 0., 0., 0.])
    js = {(l,0):np.zeros(2*l+1) for l in range(lmax+1)}
    vals = [0.7/2**l for l in range(0,lmax+1,2)]
    for l, val in zip(range(0,lmax+1,2), vals):
        js[l,0][l] = val
    full = ca.coupled_rhs(ca.pack(chart, logh, js, lmax), lmax, nterm_on=False)
    dy = reduced_rhs(np.r_[s,logh,vals], shear_matrix(lmax), np.zeros(len(vals)))
    ds, dl, dj = ca.unpack(full, lmax)
    lifted = [-2*ds[0],dl]+[dj[l,0][l] for l in range(0,lmax+1,2)]
    return float(np.max(np.abs(dy-lifted)))


def pstf(s, nu, logh, lmax):
    ls = np.arange(0,lmax+1,2)
    rates = nu*np.where(ls==0,0., np.where(ls==2,.9,1.))
    rho0 = 3*np.exp(2*logh)*(1-s*s)
    j = np.zeros(len(ls))
    j[0] = rho0
    mat = shear_matrix(lmax)
    sol = solve_ivp(lambda t,y: reduced_rhs(y, mat, rates), (0,END), np.r_[s,logh,j],
                    method="Radau", rtol=1e-10, atol=1e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    shear, logh1, rho, j2 = sol.y[:4,-1]
    h2 = np.exp(2*logh1)
    omega = rho/(3*h2)
    return {"obs":[shear,logh1-logh,omega,PI_SCALE*j2/h2], "gauss":omega+shear**2-1}


def run(s, nu, ntheta, nr, steps):
    sph = sphere.sphere(ntheta,8)
    sigma = s*np.diag([1.,1.,-2.])
    spectral = modeb.planck_state(sph,n_p=nr,lnq_min=-7,lnq_max=4.5,Sigma=sigma)
    # Fix H from this actual numerical Planck energy, without renormalizing occupancy.
    logh = .5*(spectral.moments()[0]-np.log(3*(1-s*s)))
    spectral.lnH = logh
    grey = coupled.QState(sph, sigma, np.zeros((3,3)), np.zeros(3),
                          lG=spectral.ln_ghat(), lnH=logh)
    before = spectral.lnf.copy()
    modeb.evolve(spectral, END/steps, steps, nu=nu)
    fast.evolve(grey, END/steps, steps, nu=nu)
    def record(st, d):
        return {"obs":[st.S6[0],st.lnH-logh,d["Omega"],d["Pi6"][2]],
                "gauss":d["gauss"]}
    b = record(spectral,modeb.diagnostics(spectral))
    a = record(grey,fast.diagnostics(grey))
    # Number integral in comoving q labels. Preserve units and avoid normalizing away losses.
    q = spectral.q()
    weights = sphere.nodes(sph)[1]
    def photon_number(lnf):
        radial = np.trapezoid(np.exp(lnf.reshape(-1,nr))*q**3, x=spectral.ln_q(), axis=1)
        return np.dot(weights,radial)
    b["number_relative_drift"] = photon_number(spectral.lnf)/photon_number(before)-1
    b["max_comoving_occupation_change"] = np.max(np.abs(np.exp(spectral.lnf)-np.exp(before)))
    h = {str(l):pstf(s,nu,logh,l) for l in [2,4,8]}
    return dict(s=s,nu=nu,ntheta=ntheta,nr=nr,steps=steps, Q_full=b,Q_grey=a,PSTF=h)


if __name__ == "__main__":
    cases = [(0.,2.,16,64,32),(.25,0.,16,64,64),(.25,2.,16,64,32),
             (.25,2.,16,64,64),(.25,2.,16,128,64),(.25,2.,32,128,64),
             (.25,2.,32,128,128),(.25,2.,32,192,128)]
    print(json.dumps(dict(rhs_check=rhs_reference(4),observables=["Sigma_xx","delta_logH","Omega","Pi_zz"],
                          cases=[run(*c) for c in cases]), indent=2,allow_nan=False))
