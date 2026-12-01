"""CAMB 2.0.5 reference for the R160 FLRW validation (massless neutrinos)."""
import json, sys
import numpy as np
import camb

h = 0.6736
ombh2, omch2 = 0.02237, 0.12
tcmb, neff, yhe = 2.7255, 3.046, 0.245
pars = camb.CAMBparams()
pars.set_cosmology(H0=100 * h, ombh2=ombh2, omch2=omch2, mnu=0.0, num_massive_neutrinos=0,
                   nnu=neff, YHe=yhe, TCMB=tcmb, omk=0.0, tau=0.0544)
pars.InitPower.set_params(As=2.1e-9, ns=1.0)
pars.set_for_lmax(2500, lens_potential_accuracy=0)
pars.WantTensors = False
pars.DoLensing = False
pars.set_matter_power(redshifts=[0.0], kmax=2.0)
res = camb.get_results(pars)
# Ionization history on a dense z grid (x_e per hydrogen, T_b).
z = np.concatenate([np.linspace(0, 50, 501)[:-1], np.linspace(50, 3000, 5901)[:-1], np.geomspace(3000, 2e6, 2000)])
ev = res.get_background_redshift_evolution(z, ['x_e', 'T_b'], format='array')
np.savetxt('camb_xe_tb.txt', np.column_stack([z, ev[:, 0], ev[:, 1]]), header='z x_e T_b[K] (CAMB 2.0.5)')
# Matter transfer today (synchronous gauge, CDM frame).
tr = res.get_matter_transfer_data()
kk = tr.transfer_data[0, :, 0] * h  # k/h -> 1/Mpc
dc = tr.transfer_data[camb.model.Transfer_cdm - 1, :, 0]
db = tr.transfer_data[camb.model.Transfer_b - 1, :, 0]
np.savetxt('camb_transfer.txt', np.column_stack([kk, dc, db]), header='k[1/Mpc] T_cdm T_b (delta/k^2, CAMB units)')
# Unlensed scalar C_l (muK^2, l(l+1)C_l/2pi) for ns = 1.
cl = res.get_unlensed_scalar_cls(CMB_unit='muK', raw_cl=True)
np.savetxt('camb_cls.txt', cl[:301], header='raw C_l muK^2: TT EE BB TE, As=2.1e-9 ns=1')
der = res.get_derived_params()
info = {'Omega_lambda_camb': res.get_Omega('de'), 'tau': pars.Reion.optical_depth, 'zstar': der['zstar'], 'rstar': der['rstar'],
        'H0': pars.H0, 'Omega_gamma': res.get_Omega('photon'), 'Omega_nu': res.get_Omega('neutrino'),
        'conformal_age': res.conformal_time(0.0), 'chistar': res.conformal_time(0) - res.conformal_time(der['zstar'])}
json.dump(info, open('camb_info.json', 'w'), indent=1)
print(json.dumps(info, indent=1))
