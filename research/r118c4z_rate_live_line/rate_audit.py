"""Native rate Jacobian vs independent mp scalar composition, and tiny increments.
Frozen prepared opacity linearization uses native analytic dGamma; no claim
of finite nonlinear opacity/thermal spectral derivative."""
from pathlib import Path
import numpy as np,mpmath as mp,json,hashlib
D=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
mp.mp.dps=80
def main():
 lines=(D/'NATIVE.log').read_text().splitlines();base={int(x.split(',')[1]):np.array(x.split(',')[2:],float) for x in lines if x.startswith('C4Y_BASE,')};rows=[];allj={}
 for line in lines:
  if not line.startswith('C4Z_RATE,'):continue
  y=line.split(',');id=int(y[1]);a=np.array(y[2:],float);nh,nhe,t,ne,dt=a[:5];z=a[5:9];sc=a[9:13];gamma=a[13:16];dg=a[16:25].reshape(3,3);analytic=a[25:28];native=a[28:32];J=a[32:44].reshape(3,4);ci=a[44:47];rr=a[47:50];nhm,nhem,tm,dtm=map(mp.mpf,[nh,nhe,t,dt]);zm=list(map(mp.mpf,z));gm=mp.matrix(gamma.tolist());dm=mp.matrix(dg.tolist());cim=list(map(mp.mpf,ci));rrm=list(map(mp.mpf,rr))
  def absr(q):return mp.matrix([nhm*(1-q[0]),nhem*(1-q[1]-q[2]),nhem*q[1]])
  ab0=absr(zm);ne0=nhm*zm[0]+nhem*(zm[1]+2*zm[2]);P0=nhm+nhem+ne0
  def model(q):
   ab=absr(q);nn=nhm*q[0]+nhem*(q[1]+2*q[2]);T=tm*q[3]/zm[3]*P0/(nhm+nhem+nn);ion=[nhm*q[0],nhem*q[1],nhem*q[2]]
   # Exact cold-branch rate ratios anchored to represented native rate values.
   k=(T/tm)**(-mp.mpf('.6353'));f=(tm/1e6)**mp.mpf('.7');kr=[k,k,(T/tm)**(-mp.mpf('.7'))*(1+f)/(1+f*(T/tm)**mp.mpf('.7'))];g=gm+dm*(ab-ab0)
   v=[ab[i]*(g[i]+nn*cim[i])-nn*ion[i]*rrm[i]*kr[i] for i in range(3)]
   return mp.matrix([dtm*v[0]/nhm,dtm*(v[1]-v[2])/nhem,dtm*v[2]/nhem])
  jm=np.array([[float(mp.diff(lambda t:model([zm[l]+(t if l==j else 0) for l in range(4)])[i],0)) for j in range(4)] for i in range(3)])
  scale=sc[None,:]/sc[:3,None];j=J*scale;old=(np.eye(4)-base[id][-16:].reshape(4,4))[:3];error=float(np.linalg.norm((J-jm)*scale)/np.linalg.norm(j));assert error<1e-12
  ladder=[]
  for k in [0,1,3]:
   for amp in [1e-3,1e-8,1e-13]:
    dx=[mp.mpf(sc[l])*mp.mpf(amp) if l==k else mp.mpf(0) for l in range(4)]
    v=model([zm[l]+dx[l] for l in range(4)])-model(zm);v=np.array(list(map(float,v)))/sc[:3];pred=j[:,k]*amp
    ladder.append(dict(column=k,amp=amp,relative_linearization=float(np.linalg.norm(pred-v)/max(np.linalg.norm(v),1e-300)),increment_norm=float(np.linalg.norm(v))))
  # A mixed solve deliberately retains thermal row from native FD; not a full analytic coupled solve.
  A=base[id][-16:].reshape(4,4);A1=A.copy();A1[:3]=np.eye(3,4)-j
  rows.append(dict(context=id,T=t,max_primal_abs=float(np.max(abs(analytic-native[:3]))),mp_jac_rel=error,fd_jac_rel=float(np.linalg.norm(j-old)/np.linalg.norm(j)),fd_jac_abs=float(np.max(abs(j-old))),mixed_condition=float(np.linalg.cond(A1,np.inf)),mixed_inverse_delta=float(np.linalg.norm(np.linalg.inv(A1)-np.linalg.inv(A),np.inf)),ladder=ladder))
  allj[str(id)]=j;allj[str(id)+'_mp']=jm*scale;allj[str(id)+'_fd']=old
 assert len(rows)==2
 np.savez_compressed(D/'RATE.npz',**allj);o=dict(rows=rows,source_sha=sha(D/'NATIVE.log'),scope='actual cold-branch native chemistry fractions with frozen prepared analytic opacity; high precision elementary model uses linearized captured Gamma, not independent full nonlinear transport or thermal Jacobian');(D/'RATE.json').write_text(json.dumps(o,indent=2)+'\n');print(json.dumps(o,indent=2))
if __name__=='__main__':main()
