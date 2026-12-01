import numpy as np
from reduction import reduce_goal
H=np.array([[1.,-1.],[-1.,1.]])
f=np.array([1.,0.])
r=reduce_goal(H,f,1.,1)
assert abs(r['goal']-.5)<1e-14 and abs(r['reference']-2/3)<1e-14
assert 0<=r['error']<=r['bound']+1e-14
assert abs(reduce_goal(H,f,1.,2)['error'])<1e-14
print('observable resolvent residual identity passed')
