import numpy as np, unittest
from nested_rule import rule
class TestRule(unittest.TestCase):
 def test_positive_nested(self):
  for n in [7,15,31,63,127]:
   x,w,l=rule(n)
   assert np.all(w>0) and np.all(l>=0)
   assert np.count_nonzero(l)==(n-1)//2
   for k in range(min(12,(n-1)//2)):
    exact=2/(k+1) if k%2==0 else 0.
    assert abs(w@x**k-exact)<3e-14
    assert abs(l@x**k-exact)<3e-14
if __name__=='__main__':unittest.main()
