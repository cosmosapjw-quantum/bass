import unittest,numpy as np
from robust import solve
class RobustTest(unittest.TestCase):
 def test_fixed_cardinality(self):
  v=np.array([[3.,-2.,1.,.2],[.2,2.,-1.5,.8]])
  ids,r=solve(v,2);self.assertEqual(len(set(ids)),2);self.assertLessEqual(r['final'],r['initial']+1e-14);self.assertTrue(np.allclose(r['residual'],v.sum(1)-v[:,ids].sum(1)))
 def test_seed(self):
  v=np.array([[2.,1.,-1.],[1.,1.,-1.]])
  ids,r=solve(v,1,[2]);self.assertEqual(len(ids),1);self.assertLess(r['final'],r['initial'])
if __name__=='__main__':unittest.main()
