import unittest,numpy as np
from same_nodes import same_nodes
class Test(unittest.TestCase):
 def test_measure(self):
  a=np.linspace(-1.25,-.75,17)
  for s in [.1,.7,1.]:
   x,y,w,l=same_nodes(a,s,.001,9.)
   assert np.all(w>0) and np.all(l>=0)
   assert np.max(abs(x-y))<=18*s+1e-12
   assert x.min()>a[0] and y.min()>a[0] and x.max()<a[-1] and y.max()<a[-1]
   assert abs(w.sum()-.25)<1e-11 and abs(l.sum()-.25)<1e-11
   assert abs(w@(x-y))<1e-12 and abs(l@(x-y))<1e-12
if __name__=='__main__':unittest.main()
