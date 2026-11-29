"""Independent saved-output checks for fixed-source time and compression effects."""
from pathlib import Path
import json,numpy as np,hashlib,argparse,math
D=Path(__file__).resolve().parent;G=D.parent/'r118c4ag_nonlocal_closure'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def relative(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def load(n,q,eps=None):
 name=f'n{n}_q{q}_'+('event' if eps is None else f'e{eps:g}');p=D/'runs'/name
 r=json.loads((p/'RESULT.json').read_text());a=np.load(p/'TRAJECTORY.npz');tag=f'{n}_responsive_{q}'
 return r['rows'][0],a[tag+'_u'],a[tag+'_dy'],a[tag+'_ledger'],p,r
def main():
 p=argparse.ArgumentParser();p.add_argument('phase',choices=['C6','C7','C8']);args=p.parse_args();out={'phase':args.phase,'runs':[]}
 old=np.load(G/'EVOLUTION_event.npz');parity=[]
 for n in [4,8]:
  r,u,y,led,path,meta=load(n,1);tag=f'{n}_responsive_1'
  assert np.array_equal(u,old[tag+'_u'])
  pr=dict(n=n,state_relative=relative(y,old[tag+'_dy']),ledger_relative=relative(led,old[tag+'_ledger']))
  assert max(pr['state_relative'],pr['ledger_relative'])<1e-10,pr
  parity.append(pr)
 out['q1_baseline_parity']=parity
 for path in sorted((D/'runs').iterdir()):
  if not (path/'RESULT.json').exists():continue
  meta=json.loads((path/'RESULT.json').read_text());r=meta['rows'][0];a=np.load(path/'TRAJECTORY.npz');tag=f"{r['n']}_responsive_{r['substeps']}";u=a[tag+'_u'];y=a[tag+'_dy'];l=a[tag+'_ledger']
  assert r['status']=='COMPLETE' and r['steps']==1773*r['substeps'] and len(u)==len(y)==len(l)+1
  assert r['min_scaled_stock']>0 and max(r['number_ledger_relative'],r['energy_ledger_relative'])<1e-5 and np.isfinite(y).all()
  out['runs'].append(dict(name=path.name,result_sha256=sha(path/'RESULT.json'),trajectory_sha256=sha(path/'TRAJECTORY.npz'),**r))
 if args.phase in ['C7','C8']:
  # Independent exact scalar forced-damping oracle evaluated with mpmath.
  import mpmath as mp
  mp.mp.dps=70;controls=[]
  for z in [0.,1e-12,1e-6,1.,10.,1000.]:
   for q in [1,2,4]:
    h=1/q;y=.3;g=.7;k=z
    for _ in range(q):y=(y+h*g)/(1+h*k)
    exact=mp.mpf('.3')*mp.exp(-mp.mpf(str(z)))+(mp.mpf('.7')*(-mp.expm1(-mp.mpf(str(z))))/mp.mpf(str(z)) if z else mp.mpf('.7'))
    stable=.3*math.exp(-z)+(.7*(-math.expm1(-z))/z if z else .7)
    assert abs(stable-float(exact))<2e-16
    controls.append(dict(z=z,q=q,backward_euler=y,exact=float(exact),absolute_error=abs(y-float(exact))))
  out['damped_scalar_controls']=controls
 if args.phase=='C8':
  conv=[]
  for n in [4,8]:
   a,u1,y1,l1,_,_=load(n,1);b,u2,y2,l2,_,_=load(n,2);c,u4,y4,l4,_,_=load(n,4)
   assert np.array_equal(u1,u2[::2]) and np.array_equal(u1,u4[::4])
   h1=a['collision_eV_H'];h2=b['collision_eV_H'];h4=c['collision_eV_H'];dy12=relative(y1,y2[::2]);dy24=relative(y2[::2],y4[::4])
   conv.append(dict(n=n,recoil_eV_H=[h1,h2,h4],q1_q2_relative=abs(h1-h2)/abs(h2),q2_q4_relative=abs(h2-h4)/abs(h4),recoil_difference_ratio=abs((h1-h2)/(h2-h4)),richardson_q0_eV_H=2*h4-h2,state_q1_q2_relative=dy12,state_q2_q4_relative=dy24,state_difference_ratio=dy12/dy24))
  out['temporal_convergence']=conv
  base,ub,yb,lb,_,_=load(8,2);effects=[]
  for eps in [.01,.1]:
   r,u,y,l,_,_=load(8,2,eps);assert np.array_equal(u,ub)
   effects.append(dict(epsilon=eps,state_relative=relative(y,yb),recoil_relative=abs(r['collision_eV_H']-base['collision_eV_H'])/abs(base['collision_eV_H']),recoil_eV_H=r['collision_eV_H']))
  out['compression_effects']=effects
  r4=load(4,4)[0];r8=load(8,4)[0];out['n4_n8_q4_recoil_relative']=abs(r4['collision_eV_H']-r8['collision_eV_H'])/abs(r8['collision_eV_H'])
 (D/f'VERIFY_{args.phase}.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':main()
