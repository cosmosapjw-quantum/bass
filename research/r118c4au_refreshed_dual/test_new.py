import numpy as np
from dual_math import mixed_gap, transfer_det
M=np.array([[2.,-.3],[1.,1.5]]); N=M+np.array([[.1,-.1],[0.,0.]])
b=np.array([1.,2.]); g=np.array([.7,-.2])
gap=g@(np.linalg.solve(N,b)-np.linalg.solve(M,b))
assert abs(mixed_gap(M,N,b,g)-gap)<1e-14
assert abs(transfer_det(.001,1)-.001*np.sqrt(1.001/2))<1e-17
print('dual_math scoped tests passed')
