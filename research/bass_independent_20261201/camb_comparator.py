"""External CAMB numerical reference, matched background but own thermodynamics.
Not an equal-opacity transfer benchmark; retain differences rather than fit them.
"""
import json,hashlib,time
from pathlib import Path
import numpy as np
import camb
import classical as c
D=Path(__file__).resolve().parent
start=time.monotonic()
p=camb.CAMBparams()
p.set_cosmology(H0=67.35837,ombh2=c.Ob*.6735837**2,omch2=c.Oc*.6735837**2,mnu=0.,nnu=0.,num_massive_neutrinos=0,TCMB=2.7255,YHe=.245,tau=0.)
p.InitPower.set_params(As=2.1e-9,ns=1.)
p.set_for_lmax(2200,lens_potential_accuracy=0)
p.Want_CMB_lensing=False
p.DoLensing=False
r=camb.get_results(p)
cl=r.get_unlensed_scalar_cls(CMB_unit=None,raw_cl=True)
der=r.get_derived_params()
# Compare shape after arbitrary positive normalization: no amplitude match, own recombination.
s=np.load(D/'CLASSICAL.npz');ell=s['ell'];cc=cl[ell,0]
# Finite-band thin TLA transfer is normalized to initial potential, not curvature.
# Fit no scales; use C_200 as a clearly stated display normalization only.
i=int(np.where(ell==200)[0][0]);a=s['Cl_fine'];norm=float(cc[i]/a[i])
x=dict(scope='actual installed CAMB with same H0, matter, zero neutrinos, own recombination, primordial curvature spectrum, no reionization/lensing; finite-band thin TLA shape comparison only',version=camb.__version__,module=str(Path(camb.__file__).resolve()),parameters=dict(H0=67.35837,ombh2=c.Ob*.6735837**2,omch2=c.Oc*.6735837**2,Neff=0.,YHe=.245,ns=1.),derived={k:float(v) for k,v in der.items()},ell=ell.tolist(),CAMB_Dl=(ell*(ell+1)*cc/(2*np.pi)).tolist(),TLA_shape_norm_at_200=(ell*(ell+1)*a*norm/(2*np.pi)).tolist(),ratio_TLA_CAMB_at_200_norm=(a*norm/cc).tolist(),display_normalization=norm,seconds=time.monotonic()-start)
(D/'CAMB_RESULT.json').write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
np.savez_compressed(D/'CAMB_TT.npz',Cl=cl,ell=np.arange(len(cl)))
print('CAMB',x['version'],'zstar',der['zstar'],'rstar',der['rstar'],'DAstar',der['DAstar'],flush=True)
