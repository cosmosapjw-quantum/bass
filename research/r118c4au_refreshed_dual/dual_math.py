import numpy as np
from scipy.linalg import solve
def mixed_gap(M,N,b,g):
    return float(solve(N.T,g)@((M-N)@solve(M,b)))
def transfer_det(y0,y):
    return y0/y*np.sqrt((1+y0)/(1+y))
