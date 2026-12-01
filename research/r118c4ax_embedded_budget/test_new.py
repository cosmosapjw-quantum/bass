import numpy as np
from moments import spectral_moments,priority
C=np.array([[0.,3.],[3.,0.]])
p=np.array([1.,2.]);g=np.array([0.,1.])
a=spectral_moments(C,p,g)
assert abs(a['m1']-4.5)<1e-12 and abs(a['m2']-20.25)<1e-12
assert abs(spectral_moments(C,p,g+4)['m1']-a['m1'])<1e-12
assert priority([-1.,2.],.2)==.4
print('spectral moments and calibrated ranking passed')
