import unittest,numpy as np
from assemble import choose,mixed
class TestParent(unittest.TestCase):
 def test_signed(self):
  v=np.array([8.,-7.,1.,.2]);ids=choose(v,2);self.assertEqual(len(set(ids)),2);self.assertLessEqual(abs(v.sum()-v[ids].sum()),abs(v.sum()))
 def test_parent(self):
  p={'pairs':np.array([[0,0],[0,1]]),'x1':np.arange(3.),'ptr1':np.array([0,1,2]),'edges1':np.array([1,5]),'values1':np.array([2.,3.])}
  q=dict(p,values1=np.array([4.,5.]));a=mixed(p,q,1,[1]);self.assertTrue(np.array_equal(a,np.array([[2,-2,0],[-2,7,-5],[0,-5,5.]])))
if __name__=='__main__':unittest.main()
