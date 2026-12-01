"""Independent Gauss-hypergeometric reference for the R153 scalar difference equation."""
from pathlib import Path
import mpmath as mp, numpy as np, scipy
from scipy.integrate import solve_ivp
import json,hashlib,time,sys
mp.mp.dps=60
D=Path(__file__).parent
def branch(l,y):
 a=l;b=l+mp.mpf(3)/2;c=2*l+2
 p=y**l*mp.hyp2f1(a,b,c,-y)
 s=l*p-y**(l+1)*(a*b/c)*mp.hyp2f1(a+1,b+1,c+1,-y)
 return p,s
def basis(f,y):
 if f==0:
  p=mp.atanh(1/mp.sqrt(1+y))-mp.sqrt(1+y)/y
  return mp.matrix([[1,p],[0,1/(y*mp.sqrt(1+y))]])
 if f==mp.mpf(5)/32:
  l=-mp.mpf(1)/2
  p,s=branch(l,y)
  return mp.matrix([[p,mp.diff(lambda z:branch(z,y)[0],l)],[s,mp.diff(lambda z:branch(z,y)[1],l)]])
 disc=mp.sqrt(1-32*f/5)
 a=branch((-1+disc)/2,y);b=branch((-1-disc)/2,y)
 return mp.matrix([[a[0],b[0]],[a[1],b[1]]])
start=time.perf_counter();rows=[]
eta=np.linspace(np.log(1e-3),np.log(1e4),29)
for fs in ['0','0.01','0.15','0.15625','0.2','0.4089','1']:
 f=mp.mpf(fs); y0=mp.exp(mp.mpf(float(eta[0]))); v0=mp.matrix([mp.mpf('0.7'),mp.mpf('0.2')])
 c=mp.lu_solve(basis(f,y0),v0);ref=[];imag=0.
 for t in eta:
  v=basis(f,mp.exp(mp.mpf(float(t))))*c
  imag=max(imag,float(max(abs(mp.im(x)) for x in v)))
  ref.append([float(mp.re(x)) for x in v])
 ref=np.array(ref)
 def rhs(t,v):
  y=np.exp(t);return [v[1],-8*float(f)*v[0]/(5*(1+y))-(2+3*y)*v[1]/(2*(1+y))]
 ans=solve_ivp(rhs,(eta[0],eta[-1]),[.7,.2],t_eval=eta,method='DOP853',rtol=5e-14,atol=5e-16)
 assert ans.success
 error=float(np.max(np.abs(ans.y.T-ref)))
 assert error<2e-11,(fs,error)
 rows.append({'f':fs,'max_absolute_difference':error,'max_imaginary_reference':imag,'nfev':ans.nfev,'endpoint_hypergeometric':ref[-1].tolist(),'endpoint_dop853':ans.y[:,-1].tolist()})
out={'assertion_tested':'Seven fixed f cases, initial(p,s)=(0.7,0.2), y=1e-3..1e4,29 log samples; scalar model only','reference':'mpmath60-digit Gauss 2F1 basis, parameter derivative at critical f, analytic f=0 branch','comparator':'SciPy DOP853; rtol5e-14 atol5e-16','versions':{'python':sys.version,'mpmath':mp.__version__,'numpy':np.__version__,'scipy':scipy.__version__},'source_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'rows':rows,'max_absolute_difference':max(r['max_absolute_difference'] for r in rows),'wall_seconds':time.perf_counter()-start,'exit_status':0}
(D/'HYPERGEOMETRIC_CHECK.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=2))
