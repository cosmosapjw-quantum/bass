import numpy as np
from precision_math import edge_action,projected_residual
C=np.array([[0.,2.],[2.,0.]])
a=np.array([.3,.7],dtype=np.longdouble)
F=edge_action(C,a)
assert F.dtype==np.longdouble and F.sum()==0 and F[0,1]>0
r=projected_residual(np.array([1.,2.]),np.array([1.1,1.9]),F.sum(1),np.array([0.,0.]),np.array([.2,.3]),.1,.4,.2,0)
assert abs(r[0]-.1*(.5+.4-.2*1.1))<1e-14
print('extended physical row constraint passed')
