from pathlib import Path
import numpy as np,json,hashlib
from scipy.constants import h,k,c
from numpy.polynomial.legendre import leggauss
from mathcore import laplacian_gap
D=Path(__file__).resolve().parent;AU=D.parent/'r118c4au_refreshed_dual';AT=D.parent/'r118c4at_wing_budget'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 rows=[]
 for sc in [AT,AU,D]:
  for st in ['state0','state886','state1773','state1329']:
   p=sc/'rebase'/st/'EVENT.npz';z=np.load(p);T=float(z['temperature']);nu0=float(z['nu0']);d=float(z['dnu']);nh=float(z['neutral']);den=float(z['z0'])*8*np.pi*nu0**2*d/c**3*nh
   for n in [8,16]:
    x=z[f'x{n}'];faces=np.r_[x[0],(x[:-1]+x[1:])/2,x[-1]];gl,gw=leggauss(12);l,r=faces[:-1],faces[1:];v=(l+r)[:,None]/2+(r-l)[:,None]*gl/2;w=(r-l)[:,None]*gw/2
    pi=np.sum(w*(1+d*v/nu0)**2*np.exp(-h*d*v/(k*T)),axis=1)
    C=-z[f'S{n}']/den*nh;np.fill_diagonal(C,0.)
    g=laplacian_gap(C,pi);assert all(v['residual_scaled']<1e-10 and v['null_scaled']<1e-10 for v in g['component_rows'])
    rows.append(dict(scope=sc.name,state=st,n=n,temperature=T,neutral=nh,input_sha=sha(p),**g))
 (D/'SPECTRAL.json').write_text(json.dumps(dict(scope='frozen scalar collision-only physical proper-time generator; no source, redshift, absorption or material feedback',rows=rows),indent=2,allow_nan=False)+'\n')
 print('SPECTRAL',[(r['scope'],r['state'],r['n'],r['components'],r['gap_s_inv'],r['resolved']) for r in rows],flush=True)
if __name__=='__main__':main()
