"""Positive eventwise energy-row graph from the original unordered quadrature.
Monotone quantile coupling, conductance D |xt-xs| P_ij / |xj-xi|.
For every activity a: S <= L_event <= L_chain in quadratic form.
"""
from pathlib import Path
import json,hashlib,subprocess as sp,sys,os,concurrent.futures
import numpy as np
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ae_weak_recoil';P=D.parent/'r118c4af_positive_source';R=Path.home()/'Downloads/htt_r109_original_rec';W=D.parent/'r118c4aa_calibrated_source'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 prior=Y/'weak_compiler.py';src=prior.read_text();a=src.index('        I=[a,a+1,b,b+1]');b=src.index('def job(ij):',a)
 src=src[:a]+'''        # Quantile coupling of two ordered hat distributions. When xt>=xs,
        # all nonzero joint weights have X_t>=X_s (and conversely).
        L=len(x);S,E,M=acc[n]
        for it,is_,prob in [(a,b,np.minimum(1-p,1-q)),(a,b+1,np.maximum(q-p,0)),(a+1,b,np.maximum(p-q,0)),(a+1,b+1,np.minimum(p,q))]:
            delta=x[it]-x[is_];mask=(delta!=0)&(prob>0);assert np.all(delta[mask]*dx[mask]>=0)
            g=D[mask]*prob[mask]*abs(dx[mask]/delta[mask])
            u=it[mask];v=is_[mask];h=np.bincount(u*L+v,weights=g,minlength=L*L).reshape(L,L)
            S-=h+h.T
            E+=np.bincount(u,weights=g*delta[mask],minlength=L)-np.bincount(v,weights=g*delta[mask],minlength=L)
        for idx,w in [(a,1-p),(a+1,p),(b,1-q),(b+1,q)]:
            M+=np.bincount(idx,weights=D*dx*dx*w,minlength=L)
'''+src[b:]
 # Original accumulator stores off-diagonal graph; final exact row reconstruction.
 src=src.replace('raw_row=float(np.max(abs(S.sum(1)))/np.max(abs(S)))','raw_row=0.0')
 src=src.replace('WEAK.npz','EVENT.npz').replace('WEAK.json','EVENT.json')
 gen=D/'event_compiler.py';gen.write_text(src)
 names=['state0','state886','state1773','native_snapshot'];p=np.load(P/'POSITIVE.npz');opt=np.load(D/'NONLOCAL.npz');out={};rows=[]
 def run(name):
  z=np.load(Y/name/'WEAK.npz');cmd=[sys.executable,str(gen),'--rec',str(R),'--out',str(D/name),'--workers','2','--temperature',str(float(z['temperature'])),'--neutral',str(float(z['neutral']))]
  if name=='native_snapshot':cmd+=['--native-chart',str(Y/'NATIVE_CHART.npz')]
  with (D/(name+'_event.log')).open('w') as f:r=sp.run(cmd,env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},stdout=f,stderr=sp.STDOUT,timeout=360)
  assert r.returncode==0,(name,r.returncode)
  return name
 with concurrent.futures.ThreadPoolExecutor(2) as ex:list(ex.map(run,names))
 for name in names:
  z=np.load(Y/name/'WEAK.npz');a=np.load(D/name/'EVENT.npz');assert np.array_equal(a['pairs'],z['pairs']) and np.array_equal(a['mass'],z['mass']) and np.array_equal(a['m2'],z['m2'])
  for n in ([0,1,2,4,8] if name=='native_snapshot' else [1,2,4,8]):
   tag=f'{name}_{n}';x=z[f'x{n}'];S=z[f'S{n}'];L=a[f'S{n}'];C=p[tag+'_L'];Q=opt[tag+'_selected'];b=z[f'E{n}'];norm=np.linalg.norm(C,2)
   assert np.array_equal(x,a[f'x{n}']) and np.max(L-np.diag(L.diagonal()))<=0 and np.linalg.norm(L@x-b)/np.linalg.norm(b)<1e-10
   ev1=float(np.linalg.eigvalsh(L-S)[0]/norm);ev2=float(np.linalg.eigvalsh(C-L)[0]/norm);assert min(ev1,ev2)>-1e-10,(name,n,ev1,ev2)
   m=[]
   for k,v in [('linear',x),('quadratic',x*x),('cubic',x**3),('smooth',np.sin(x/4)),('localized',np.exp(-x*x/4)),('oscillatory',np.cos(1.3*x))]:
    v=v-v.mean();form=lambda A:float(.5*np.sum(-A*(v[:,None]-v[None,:])**2));f=form(S);u=form(L);c=form(C)
    assert u>=f-1e-10*max(c,1e-300) and u<=c+1e-10*max(c,1e-300)
    m.append(dict(mode=k,event_ratio=u/f,chain_ratio=c/f,optimized_ratio=form(Q)/f,action_relative=float(np.linalg.norm((L-S)@v)/np.linalg.norm(S@v))))
   r=dict(source=name,n=n,nodes=len(x),row_relative=float(np.linalg.norm(L@x-b)/np.linalg.norm(b)),lower_eigen_scaled=ev1,upper_eigen_scaled=ev2,edges=int(np.count_nonzero(np.triu(L,1))),modes=m);rows.append(r);out[tag+'_L']=L;out[tag+'_x']=x
   print(name,n,r['row_relative'],ev1,ev2,[(q['mode'],q['event_ratio']) for q in m],flush=True)
 np.savez_compressed(D/'EVENT_GRAPH.npz',**out);(D/'EVENT_GRAPH.json').write_text(json.dumps(dict(rows=rows,prior_compiler_sha=sha(prior),compiler_sha=sha(gen),positive_sha=sha(P/'POSITIVE.npz'),inputs={n:sha(Y/n/'WEAK.npz') for n in names},scope='source-owned monotone-quantile energy-row graph with PSD sandwich; not a fit; exact quadrature reused'),indent=2)+'\n')
if __name__=='__main__':main()
