import numpy as np
from calibration import cut_metrics,compare
C=np.array([[0.,1.,0.],[1.,0.,2.],[0.,2.,0.]])
pi=np.array([1.,2.,3.]);x=np.arange(3.)
r=cut_metrics(C,pi,np.array([True,False,False]),x)
assert abs(r['rate_s_inv']-1.2)<1e-14 and 0<=r['overlap_x2']<=1
p=compare(-1.,.4,.01)
assert p['sign_agrees']==False and abs(p['signed_ratio']+.4)<1e-14
assert compare(0.,1.,0.)['signed_ratio'] is None
print('cut and proxy comparison regression passed')
