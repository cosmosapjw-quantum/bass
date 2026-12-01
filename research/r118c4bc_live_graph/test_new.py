import numpy as np
from graph_math import pair_goal
C=np.array([[0.,2.],[2.,0.]]);x=np.array([0.,1.]);a=np.array([.3,.7])
assert abs(pair_goal(C,x,a)+.8)<1e-14
print('pair energy identity passed')
