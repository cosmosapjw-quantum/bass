from pathlib import Path
import numpy as np,math,json,hashlib
from rank import weight,parent,W0,A,AU,D,read
from mathcore import envelope
def main():
 lo=np.load(D/'base/state0/REFERENCE.npz');hi=np.load(D/'higher/state0/REFERENCE.npz');ids=lo['indices'];assert np.array_equal(ids,hi['indices']) and len(ids)==1
 ref=dict(np.load(A/'joint/state0/EVENT.npz'));i=int(ids[0]);assert np.array_equal(hi['pairs'],lo['pairs']) and np.array_equal(hi['pairs'],ref['pairs'][ids])
 for k in ['nu0','dnu','z0','temperature','neutral']:assert np.array_equal(lo[k],hi[k]) and np.array_equal(lo[k],ref[k])
 out=[]
 for n in [8,16]:
  w=weight(ref,n,'state0',AU/'final_dual');a,b,_=parent(ref,n,i)
  def block(z,lane):return z[f'{lane}_0_{n}_edges'],z[f'{lane}_0_{n}_values']
  q7=block(lo,'hi');q3=block(lo,'lo');q15=block(hi,'hi');q7b=block(hi,'lo')
  def calc(x,y):return envelope(w,x[1],x[0],y[1],y[0])
  d73=calc(q3,q7);d157=calc(q7,q15);d15embed=calc(q7b,q15);dup=calc(q7,q7b);ref7=calc((a,b),q7);ref15=calc((a,b),q15)
  assert abs(d157[0]-(ref15[0]-ref7[0]))<1e-22
  out.append(dict(n=n,parent=i,hi7_minus_lo3=d73,hi15_minus_hi7=d157,hi15_minus_embedded7=d15embed,hi7_duplicate_difference=dup,joint_to_7=ref7,joint_to_15=ref15,ratio_abs=abs(d157[0])/abs(d73[0]) if d73[0] else None))
 (D/'ORDER_CHECK.json').write_text(json.dumps(dict(rows=out,low_sha=hashlib.sha256((D/'base/state0/REFERENCE.npz').read_bytes()).hexdigest(),high_sha=hashlib.sha256((D/'higher/state0/REFERENCE.npz').read_bytes()).hexdigest(),scope='Same positive angular quadrature, frequency order7 vs15, independent evaluation; finite difference not continuum upper bound'),indent=2)+'\n')
 print(out,flush=True)
if __name__=='__main__':main()
