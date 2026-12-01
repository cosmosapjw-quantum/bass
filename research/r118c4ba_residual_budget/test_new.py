import numpy as np
from residual_math import decompose
M=np.array([[2.,-.1],[.2,1.5]]);B=np.array([[1.,0],[1.,1.]])
f=np.array([[.1,-.2],[.2,.1]]);r=np.array([[.01,.02],[-.01,.04]])
g=np.array([[.3,-.2],[.1,.4]])
z=decompose(M,B,f,r,g)
assert abs(z['goal']-z['mixed']+z['residual'])<1e-14
assert abs(z['residual'])>1e-5
print('residual-weighted goal identity passed')
