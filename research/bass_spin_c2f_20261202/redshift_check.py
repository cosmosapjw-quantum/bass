"""Finite axisymmetric Bianchi I temperature and brightness projections."""
import json
import numpy as np
from scipy.special import roots_legendre, eval_legendre
x, weight = roots_legendre(128)
def project(e, power):
    d = np.exp(2*e)*(1-x*x) + np.exp(-4*e)*x*x
    f = d**(-power/2)
    return np.array([0.5*(2*l+1)*np.dot(weight, f*eval_legendre(l,x)) for l in (0,2,4)])
h=2e-4
checks={}
for power, first, second in [(1,[0,2,0],[-4/5,-2/7,108/35]), (4,[0,8,0],[8/5,40/7,864/35])]:
    plus,zero,minus=(project(e,power) for e in (h,0,-h))
    slope=(plus-minus)/(2*h)
    even=((plus-zero)+(minus-zero))/(2*h*h)
    checks[str(power)]={'slope':slope.tolist(),'even':even.tolist(),'slope_error':float(max(abs(slope-first))),'even_error':float(max(abs(even-second)))}
    assert checks[str(power)]['slope_error'] < 2e-6 and checks[str(power)]['even_error'] < 1e-5
checks['number_defect']=float(max(abs(project(e,3)[0]-1) for e in (-.2,-.1,.1,.2)))
assert checks['number_defect']<5e-13
print(json.dumps(checks,indent=2))
