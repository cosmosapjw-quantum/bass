import numpy as np
ld=np.longdouble
def edge_action(C,a):
    a=np.asarray(a,dtype=ld);return np.asarray(C,dtype=ld)*(a[None,:]-a[:,None])
def projected_residual(prev,y,co,ad,at,dt,blue,redrate,ix):
    prev=np.asarray(prev,ld);y=np.asarray(y,ld)
    r=prev+ld(dt)*(co+ad+at)-y
    r[ix]=np.sum(prev-y,dtype=ld)+ld(dt)*(np.sum(at,dtype=ld)+ld(blue)-ld(redrate)*y[0])
    return r
