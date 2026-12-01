import numpy as np
def pair_goal(C,x,a):
    i,j=np.triu_indices(len(x),1)
    return float(np.sum((x[i]-x[j])*C[i,j]*(a[j]-a[i])))
