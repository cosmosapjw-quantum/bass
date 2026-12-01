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
