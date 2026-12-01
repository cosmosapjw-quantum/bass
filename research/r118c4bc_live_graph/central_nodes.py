"""Open positive nested quadrature on a same-cell Gaussian-scaled domain."""
import numpy as np
from nested_rule import rule
def same_nodes(a,s,pole,ymax,order=7):
 lo,hi=a[[0,-1]];h=a[1]-a[0]
 assert s>0 and np.max(abs(np.diff(a)-h))<1e-12
 br=np.r_[((a[:,None]+a[None,:])/2).ravel(),a-s*ymax,a+s*ymax]
 # Include intersections of Gaussian breakpoints with both physical hat grids.
 gy=np.unique(np.clip(np.array([-ymax,-10.,-8.,-6.,-4.,-2.,-1.,0.,1.,2.,4.,6.,8.,10.,ymax]),-ymax,ymax))
 br=np.r_[br,(a[:,None]+s*gy[None,:]).ravel()]
 half=min(.08,.45*(hi-lo))
 if lo<0<hi:
  poles=pole*2.**np.arange(0,16);poles=poles[poles<half];br=np.r_[br,-half,-poles,0,poles,half]
 br=np.unique(np.round(np.clip(br,lo,hi),14));br=br[np.r_[True,np.diff(br)>1e-13]]
 U=[];W=[];L=[]
 for b,c in zip(br[:-1],br[1:]):
  if lo<0<hi and abs(b)<=half+1e-13 and abs(c)<=half+1e-13:
   z,w,l=rule(2*order+1);aa=np.arctan(b/pole);bb=np.arctan(c/pole);t=(aa+bb)/2+(bb-aa)*z/2;u=pole*np.tan(t);jac=(bb-aa)/2*pole/np.cos(t)**2
  else:
   z,w,l=rule(order);u=(b+c)/2+(c-b)*z/2;jac=(c-b)/2
  U.extend(u);W.extend(w*jac);L.extend(l*jac)
 u=np.array(U);w=np.array(W);l=np.array(L)
 v=np.minimum(np.minimum(u-lo,hi-u),s*ymax)
 # p=q when 2v/h is an integer; include all candidate roots.
 cuts=np.sort(np.clip(np.c_[-v,v,a[None,:]-u[:,None],u[:,None]-a[None,:],np.broadcast_to(np.arange(-16,17)*h/2,(len(u),33)),np.broadcast_to(s*gy,(len(u),len(gy)))],-v[:,None],v[:,None]),axis=1)
 vl,vr=cuts[:,:-1],cuts[:,1:];ii,jj=np.where(vr-vl>1e-13)
 left,right=vl[ii,jj],vr[ii,jj];z,wv,lv=rule(order);q=(left+right)[:,None]/2+(right-left)[:,None]*z/2
 return ((u[ii,None]+q).ravel(),(u[ii,None]-q).ravel(),(w[ii,None]*(right-left)[:,None]*wv).ravel(),(l[ii,None]*(right-left)[:,None]*lv).ravel())
