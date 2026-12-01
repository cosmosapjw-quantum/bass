"""Weighted spectral moments without forming a numerically ill-conditioned gap."""
from pathlib import Path
import numpy as np,math,json,hashlib
from scipy.constants import h,k,c
from numpy.polynomial.legendre import leggauss
D=Path(__file__).resolve().parent;W=D.parent/'r118c4aw_proxy_calibration'
def priority(proxy,ratio):
    assert ratio>=0 and np.isfinite(ratio)
    return max(abs(x) for x in proxy)*ratio
def spectral_moments(C,p,g):
    C=np.asarray(C,float);p=np.asarray(p,float);g=np.asarray(g,float)
    assert np.all(C>=0) and np.array_equal(C,C.T) and np.all(p>0)
    v=g-float(p@g/p.sum());V=float(p@(v*v));assert V>0
    diff=g[:,None]-g[None,:];edge=C*np.square(diff);E=.5*float(edge.sum())
    flux=(C*diff).sum(1);m1=E/V;m2=float(np.sum(flux*flux/p))/V
    # independent positive edge Dirichlet action, with weighted mean shift.
    assert abs(float(v@flux)-E)<1e-12*max(E,1e-300)
    assert m2>=m1*m1*(1-1e-12)
    return dict(m1=m1,m2=m2,variance=max(0.,m2-m1*m1),spectral_width_over_mean=math.sqrt(max(0.,m2-m1*m1))/m1 if m1 else 0.,variance_norm=V,dirichlet=E,markov_at_10mean=.1,paley_zygmund_half=.25*m1*m1/m2 if m2 else 0.,jensen_at_mean_time=math.exp(-1))
def main():
 rows=[]
 for root in [W,D]:
  for st in ['state0','state886','state1773','state1329']:
   f=root/'rebase'/st/'EVENT.npz';z=np.load(f);T=float(z['temperature']);nu0=float(z['nu0']);d=float(z['dnu']);nh=float(z['neutral']);den=float(z['z0'])*8*np.pi*nu0**2*d/c**3*nh
   for n in [8,16]:
    x=z[f'x{n}'];faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];gl,gw=leggauss(12);l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
    p=np.sum(w*(1+d*v/nu0)**2*np.exp(-h*d*v/(k*T)),axis=1)
    C=-z[f'S{n}']/den*nh;np.fill_diagonal(C,0)
    for name,g in [('x',x),('x2',x*x)]:
     res=spectral_moments(C,p,g);res.update(scope=root.name,state=st,n=n,observable=name,source_sha=hashlib.sha256(f.read_bytes()).hexdigest());rows.append(res)
     print(root.name,st,n,name,res['m1'],res['m2'],flush=True)
 (D/'MOMENTS.json').write_text(json.dumps(dict(scope='Frozen collision-only operator; positive spectral probability moments and exact-arithmetic inequalities; no actual eigenmode claim',rows=rows),indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
