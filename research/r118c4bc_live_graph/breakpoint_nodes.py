"""Positive shared Fejer samples split at actual hat and quantile branch boundaries."""
import numpy as np, math
from nested_rule import rule
def uv_rule(a,b,pole,half,order=7,pole_order=15):
 at,bt=a[[0,-1]];as_,bs=b[[0,-1]];lo=(at+as_)/2;hi=(bt+bs)/2
 br=np.r_[((a[:,None]+b[None,:])/2).ravel(),lo,hi]
 if lo<0<hi:br=np.r_[br,max(lo,-half),0,min(hi,half)]
 br=np.unique(np.round(br,13));X=[];Y=[];W=[];L=[]
 for left,right in zip(br[:-1],br[1:]):
  if right-left<1e-12:continue
  if lo<0<hi and abs(left)<=half+1e-12 and abs(right)<=half+1e-12:
   z,w,l=rule(pole_order);aa=np.arctan(left/pole);bb=np.arctan(right/pole);t=(aa+bb)/2+(bb-aa)*z/2;us=pole*np.tan(t);jac=(bb-aa)/2*pole/np.cos(t)**2
  else:
   z,w,l=rule(order);us=(left+right)/2+(right-left)*z/2;jac=(right-left)/2
  for u,wu,lu in zip(us,w*jac,l*jac):
   vl=max(at-u,u-bs);vr=min(bt-u,u-as_);cuts=np.unique(np.r_[vl,vr,a[(a-u>vl)&(a-u<vr)]-u,u-b[(u-b>vl)&(u-b<vr)]])
   for v0,v1 in zip(cuts[:-1],cuts[1:]):
    if v1-v0<1e-13:continue
    mid=(v0+v1)/2;i=np.clip(np.searchsorted(a,u+mid)-1,0,len(a)-2);j=np.clip(np.searchsorted(b,u-mid)-1,0,len(b)-2)
    da=a[i+1]-a[i];db=b[j+1]-b[j];q=(da*(u-b[j])-db*(u-a[i]))/(da+db)
    zc=[v0,q,v1] if v0+1e-13<q<v1-1e-13 else [v0,v1]
    z,w0,l0=rule(order)
    for aa,bb in zip(zc[:-1],zc[1:]):
     v=(aa+bb)/2+(bb-aa)*z/2
     X.extend(u+v);Y.extend(u-v);W.extend(wu*(bb-aa)*w0);L.extend(lu*(bb-aa)*l0)
 return tuple(np.array(v) for v in [X,Y,W,L])
def tensor_rule(a,b,order=7):
 # Within each finest hat rectangle p=q is its diagonal. Duffy maps both triangles.
 z,w,l=rule(order);p=(1+z)/2;w=w/2;l=l/2
 u=p[:,None];v=p[None,:];x1=np.broadcast_to(u,(len(p),len(p)));x2=u*v
 W=(w[:,None]*w[None,:]*u).ravel();L=(l[:,None]*l[None,:]*u).ravel()
 X=[];Y=[];A=[];B=[]
 for aa,ab in zip(a[:-1],a[1:]):
  for ba,bb in zip(b[:-1],b[1:]):
   jac=(ab-aa)*(bb-ba)
   for r,s in [(x1,x2),(x2,x1)]:
    X.extend((aa+(ab-aa)*r).ravel());Y.extend((ba+(bb-ba)*s).ravel());A.extend(W*jac);B.extend(L*jac)
 return tuple(np.array(v) for v in [X,Y,A,B])
