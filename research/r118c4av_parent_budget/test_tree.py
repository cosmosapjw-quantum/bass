import numpy as np
from tree_bounds import bounds
C=np.array([[0.,1.,0.],[1.,0.,1.],[0.,1.,0.]])
b=bounds(C,np.ones(3))
assert b['lower_s_inv'] <= 1 <= b['upper_s_inv']
assert abs(b['trace_lower_s_inv']-.75)<1e-13
assert abs(b['cut_upper_s_inv']-1.5)<1e-13
print('positive path lower/cut upper regression passed')
