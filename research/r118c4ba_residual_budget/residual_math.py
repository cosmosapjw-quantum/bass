import numpy as np
def decompose(M,B,f,r,g):
    ys=[];y=np.zeros(M.shape[0])
    for a,b in zip(f,r):y=np.linalg.solve(M,B@y+a-b);ys.append(y.copy())
    zs=[];z=np.zeros_like(y)
    for a in g[::-1]:z=np.linalg.solve(M.T,a+B.T@z);zs.append(z.copy())
    zs=np.array(zs[::-1]);ys=np.array(ys)
    return dict(goal=float(np.sum(g*ys)),mixed=float(np.sum(zs*f)),residual=float(np.sum(zs*r)))
