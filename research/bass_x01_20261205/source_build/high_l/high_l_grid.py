import json
import math
import numpy as np

from high_l_conditioning import D, fs, pack, reference

def solve_gl(n,policy):
    def P(z,T):
        a,b=T(1),T(0)
        for j in range(n):
            a,b=((2*j+1)*z*a-j*b)/(j+1),a
        dp=n*(z*a-b)/(z*z-1)
        return a,dp
    if policy=='wide':
        T=D; pi=np.arccos(T(-1)); stop=np.finfo(D).eps/2
    else:
        T=float; pi=math.pi; stop=1e-15
    x=np.empty(n,dtype=T); w=x.copy()
    for j in range((n+1)//2):
        z=(np.cos if policy=='wide' else math.cos)(pi*(j+T(.75))/(n+T(.5)))
        for i in range(100):
            v,d=P(z,T); delta=v/d; z-=delta
            if abs(delta)<stop: break
        if policy!='old':
            v,d=P(z,T)
        x[j],x[-1-j]=-z,z
        w[j]=w[-1-j]=2/((1-z*z)*d*d)
    return x,w
def grid(policy):
    xr,wr=solve_gl(96,policy); xc,wc=solve_gl(24,policy)
    pi=np.arccos(D(-1)) if policy=='wide' else np.pi
    ph=2*pi*(np.arange(24,dtype=xr.dtype)+.5)/24; sn=np.sqrt(1-xc*xc)
    nh=np.stack([np.outer(sn,np.cos(ph)).ravel(),np.outer(sn,np.sin(ph)).ravel(),np.outer(xc,np.ones_like(ph)).ravel()],axis=-1)
    return 3*(1+xr)/(1-xr),wr*6/((1-xr)**2),nh,np.outer(wc,np.full_like(ph,2*pi/24)).ravel()
orig=(fs._Q,fs._DQ,fs._NHAT,fs._WANG)
rows={}
for policy in ['wide','numpy','old','corrected']:
    fs._Q,fs._DQ,fs._NHAT,fs._WANG=orig if policy=='numpy' else grid(policy)
    row={}
    for t in [0.,float.fromhex('0x1.9999999999999p-3')]:
        vals=reference(t)
        row[str(t)]=np.array([vals[0][0],vals[1][2],vals[2][2,2]])
    rows[policy]=row
out={'units':'rho, q_z, pi_zz; longdouble integrands and accumulation; analytic GL-wide is the finite grid reference, with all backgrounds from the represented time','precision_bits':int(np.finfo(D).nmant),'differences':{}}
for p,dct in rows.items():
    out['differences'][p]={t:pack(vals-rows['wide'][t]) for t,vals in dct.items()}
out['wide_values']={t:[str(e) for e in vals] for t,vals in rows['wide'].items()}
print(json.dumps(out,indent=2))
