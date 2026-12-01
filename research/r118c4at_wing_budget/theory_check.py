from pathlib import Path
import json, math, sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.linalg import expm

D=Path(__file__).resolve().parent
R=D.parent.parent
rng=np.random.default_rng(20261201)
rows=[]
event=np.load(D.parent/'r118c4am_signed_pairs/joint/state886/EVENT.npz')
for n in [8,16]:
    x=event[f'x{n}']
    xt=rng.uniform(x[0],x[-1],257)
    xs=rng.uniform(x[0],x[-1],257)
    xt[0]=xs[0]=x[len(x)//2]
    a=np.clip(np.searchsorted(x,xt,side='right')-1,0,len(x)-2)
    b=np.clip(np.searchsorted(x,xs,side='right')-1,0,len(x)-2)
    p=(xt-x[a])/(x[a+1]-x[a]);q=(xs-x[b])/(x[b+1]-x[b])
    edges=[]
    for i,j,pr in [(a,b,np.minimum(1-p,1-q)),(a,b+1,np.maximum(q-p,0)),
                   (a+1,b,np.maximum(p-q,0)),(a+1,b+1,np.minimum(p,q))]:
        dd=x[i]-x[j];keep=(dd!=0)&(pr>0)
        assert np.all(dd[keep]*(xt-xs)[keep]>=0)
        c=np.zeros(len(xt));c[keep]=pr[keep]*abs((xt-xs)[keep]/dd[keep])
        edges.append((i,j,c))
    K=np.exp(rng.normal(size=(13,len(xt))))
    wa=rng.uniform(.01,1,13);wv=rng.uniform(.01,1,len(xt))
    S0=np.zeros((len(x),len(x)));S1=np.zeros_like(S0)
    E=np.zeros(len(x))
    def add(S,D0):
        for i,j,c in edges:
            h=D0*c
            np.add.at(S,(i,j),-h);np.add.at(S,(j,i),-h)
            np.add.at(S,(i,i),h);np.add.at(S,(j,j),h)
    for k in range(13):
        add(S0,wa[k]*wv*K[k])
    collapsed=wa@K
    add(S1,wv*collapsed)
    weights=rng.normal(size=S0.shape);weights=(weights+weights.T)/2
    np.fill_diagonal(weights,0)
    direct=0.
    for i,j,c in edges:
        direct+=math.fsum(wv*collapsed*c*weights[i,j])
    graph=math.fsum((-np.triu(S1,1)*weights).ravel())
    err=np.linalg.norm(S0-S1)/np.linalg.norm(S0)
    jerr=abs(direct-graph)/max(math.fsum(abs((-np.triu(S1,1)*weights).ravel())),1e-300)
    m2=float((wv*collapsed)@((xt-xs)**2))
    m2err=abs(float(x@S1@x)-m2)/m2
    null=np.linalg.norm(S1@np.ones(len(x)))/np.linalg.norm(S1)
    assert max(err,jerr,m2err,null)<3e-13
    rows.append(dict(n=n,matrix_relative=err,direct_goal_absolute_scale_relative=jerr,
                     jump2_relative=m2err,number_null_relative=null,
                     density_shape=list(K.shape),synthetic_density_on_actual_grid=True))
lam,f=sp.symbols('lam f')
roots=sp.solve(lam**2+lam+sp.Rational(8,5)*f,lam)
symbolic=[sp.simplify(v**2+v+sp.Rational(8,5)*f)==0 for v in roots]
assert all(symbolic)
radiation=[]
for ff in [0.,.01,.1,5/32,.2,.4089135831658588,1.]:
    A=np.array([[-1.,-1.6*ff],[1.,0.]])
    u=np.array([.7,1.])
    t=6.
    z=solve_ivp(lambda t,y:A@y,[0,t],u,method='DOP853',rtol=1e-12,atol=1e-14)
    exact=expm(t*A)@u
    error=float(np.max(abs(z.y[:,-1]-exact)))
    assert z.success and error<2e-12
    radiation.append(dict(f=ff,exact_matrix_exponential_error=error,steps=len(z.t)-1,
      slow_relative_exponent=None if ff==0 else float((5-math.sqrt(1-6.4*ff))/2) if ff<5/32 else 2.5))
out=dict(assertion_tested='Finite 13-angle x257-frequency projection commutation on actual BASS grids with synthetic positive densities; exact radiation polynomial and independent ODE vs matrix exponential',
         projection=rows,radiation=radiation,symbolic_polynomial=all(symbolic),
         status='NUMERICALLY_CHECKED_SCOPED',no_actual_kernel_claim=True)
(D/'THEORY_CHECK.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
print(json.dumps(out,indent=2))
