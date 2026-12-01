import numpy as np
from rational import variational,rational_basis
H=np.array([[1.,-1.],[-1.,1.]])
f=np.array([1.,0.]);A=np.eye(2)+H;u=np.array([.3,.2])
q,b=variational(A,f,u);ref=f@np.linalg.solve(A,f)
assert q<=ref<=q+b+1e-14
V,_,_=rational_basis(H,f,1.,2,[.2,2.])
assert V.shape==(2,2) and np.max(abs(V.T@V-np.eye(2)))<1e-14
print('variational enclosure and rational orthogonality passed')
