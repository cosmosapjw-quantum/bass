import unittest,numpy as np
from central_nodes import same_nodes
class Test(unittest.TestCase):
 def test_positive_measure(self):
  for n in [7,15]:
   x,y,w,l=same_nodes(np.linspace(-.25,.25,17),.4,.001,9.,n)
   assert np.all(w>0) and np.all(l>=0)
   assert np.max(np.abs(x-y))<=7.2
   assert abs(w.sum()-.25)<2e-8 and abs(l.sum()-.25)<2e-6
   assert abs(w@(x-y))<1e-12
 def test_cutoff(self):
  x,y,w,l=same_nodes(np.linspace(-.25,.25,17),.005,.001,9.,7)
  assert np.max(abs(x-y))<.09
  # Exact truncated square area: a^2-(a-2vmax)^2.
  assert abs(w.sum()-(.25-(.5-.09)**2))<2e-8
if __name__=='__main__':unittest.main()
