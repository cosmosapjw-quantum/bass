import numpy as np
from functools import lru_cache
@lru_cache(None)
def single(n):
 assert n>=3 and (n+1)&n==0
 theta=np.arange(1,n+1)*np.pi/(n+1);k=np.arange(1,n+1,2)
 x=np.cos(theta);w=4/(n+1)*np.sin(theta)*(np.sin(theta[:,None]*k)@(1/k))
 assert np.all(w>0)
 return x,w
@lru_cache(None)
def rule(n):
 x,w=single(n);y,z=single((n-1)//2);l=np.zeros(n);l[1::2]=z
 assert np.array_equal(x[1::2],y)
 return x,w,l
