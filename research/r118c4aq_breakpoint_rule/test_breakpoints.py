import unittest,numpy as np
from breakpoint_nodes import uv_rule,tensor_rule
class Test(unittest.TestCase):
 def test_positive_area_and_moments(self):
  a=np.linspace(-2,-1,17);b=np.linspace(.1,1.0,17)
  for f in [lambda:uv_rule(a,b,.01,.05),lambda:tensor_rule(a,b)]:
   x,y,w,l=f()
   assert np.all(w>0) and np.all(l>=0)
   for v in [w,l]:
    self.assertAlmostEqual(v.sum(),.9,places=11)
    self.assertAlmostEqual(v@x,-1.35,places=11)
    self.assertAlmostEqual(v@y,.495,places=11)
if __name__=='__main__':unittest.main()
