import numpy as np,json
from scipy.linalg import expm,eigvalsh
from numpy.polynomial.legendre import leggauss
from pathlib import Path
from math import factorial
q,w=leggauss(4); rays=[];weights=[]
for z,ww in zip(q,w):
 for j in range(8):
  p=2*np.pi*(j+.5)/8;n=np.array([np.sqrt(1-z*z)*np.cos(p),np.sqrt(1-z*z)*np.sin(p),z]);D=np.array([[1.1,.08,0],[.08,.96,.04],[0,.04,1.]])
  v=D@n;r=np.linalg.norm(v);n=v/r;e=np.eye(3)[np.argmin(abs(n))];e-=n*(e@n);e/=np.linalg.norm(e);f=np.cross(n,e)
  rays.append(np.stack([e,f],axis=1));weights.append(ww/16*np.linalg.det(D)/r**3)
E=np.array(rays);w=np.array(weights);N=len(w);P=E@E.transpose(0,2,1);L=1.5*E.transpose(0,2,1)@np.einsum('i,ijk->jk',w,P)@E
def pack(a):return np.stack([a[:,0,0],a[:,1,1],np.sqrt(2)*a[:,0,1]],axis=1).ravel()
def unpack(a):
 a=a.reshape(N,3);return np.stack([a[:,0],a[:,2]/np.sqrt(2),a[:,2]/np.sqrt(2),a[:,1]],axis=1).reshape(N,2,2)
def action(y):
 b=unpack(y/np.repeat(np.sqrt(w),3));m=np.einsum('i,ijk->jk',w,E@b@E.transpose(0,2,1));z=1.5*E.transpose(0,2,1)@m@E-.5*(L@b+b@L)
 return pack(z)*np.repeat(np.sqrt(w),3)
C=np.column_stack([action(v) for v in np.eye(3*N)]);ev=eigvalsh(C);y=pack(np.tile(np.eye(2),(N,1,1)))*np.repeat(np.sqrt(w),3);y+=.1*np.sin(np.arange(3*N))
res=[]
for t in [.01,1.,10.,100.]:
 s=max(1,int(np.ceil(6*t*w.sum())));a=t/s*C;v=y.copy()
 for _ in range(s):
  p=v.copy();r=v.copy()
  for j in range(1,17):p=a@p/j;r+=p
  v=r
 ref=expm(t*C)@y;res.append(dict(tau=t,scale=s,rel=float(np.linalg.norm(v-ref)/np.linalg.norm(ref))))
o=dict(sym=float(np.max(abs(C-C.T))),eigen_range=[float(ev[0]),float(ev[-1])],norm_bound=float(3*w.sum()),rows=res)
(Path(__file__).parent/'R7_NUMERIC.json').write_text(json.dumps(o,indent=2)+'\n');print(o)
assert max(v['rel'] for v in res)<1e-12 and ev[-1]<1e-12
