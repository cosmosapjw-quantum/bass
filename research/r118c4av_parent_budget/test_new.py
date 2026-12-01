import numpy as np
from mathcore import envelope,laplacian_gap
s,e=envelope(np.array([2.,-1.]),np.array([1.,2.]),np.array([0,1]),np.array([2.,1.]),np.array([0,1]))
assert abs(s-3)<1e-14 and abs(e-3)<1e-14
C=np.array([[0.,1.,0.],[1.,0.,1.],[0.,1.,0.]])
z=laplacian_gap(C,np.ones(3))
assert z['components']==1 and abs(z['gap_s_inv']-1)<1e-12
assert z['dirichlet_relative']<1e-12
print('envelope and gap tests passed')
