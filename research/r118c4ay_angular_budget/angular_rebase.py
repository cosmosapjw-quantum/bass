from pathlib import Path
import json,math,hashlib,shutil,numpy as np
from scipy.constants import c
from mathcore import envelope
D=Path(__file__).resolve().parent;X=D.parent/'r118c4ax_embedded_budget';W=D.parent/'r118c4aw_proxy_calibration'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def read(p):return json.loads(Path(p).read_text())
def get(z,l,k,n):return (z[f'{l}_{k}_{n}_edges'],z[f'{l}_{k}_{n}_values'],z[f'{l}_{k}_{n}_E'])
def weight(a,n):
 z=np.load(X/'final_dual'/f'WEIGHT_{n}.npz');ww=z['W'][int(np.flatnonzero(z['state_names']=='state0')[0])]
 N=len(a[f'x{n}']);out=np.zeros(N*N)
 den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
 out[z['edge_i']*N+z['edge_j']]=ww/den;return out
def main():
 pool=read(D/'POOL.json');meta=read(D/'angular2/REFERENCE.json');assert meta['sha']==sha(D/'angular2/REFERENCE.npz') and meta['angular_mul']==2 and meta['order']==7
 ids=pool['indices'];z=np.load(D/'angular2/REFERENCE.npz');assert z['indices'].tolist()==ids and set(ids)<=set(pool['previously_refined'])
 O=D/'rebase';O.mkdir(exist_ok=False);lift={};rows=[]
 for state in ['state0','state886','state1773','state1329']:
    old=X/'rebase'/state/'EVENT.npz';a=np.load(old);dest=O/state/'EVENT.npz';dest.parent.mkdir()
    if state!='state0':shutil.copy2(old,dest);assert sha(dest)==sha(old)
    else:
      out={k:a[k].copy() for k in a.files}
      for n in [8,16]:
        x=a[f'x{n}'];C=-np.triu(a[f'S{n}'],1);flat=C.ravel();En=a[f'E{n}'].copy();w=weight(a,n);local=[]
        for j,v in enumerate(pool['old_blocks']):
          i=v['index'];k=v['slot'];prior=np.load(v['current']);base=np.load(v['angular1_order7']);assert int(prior['indices'][k])==int(base['indices'][k])==i
          assert np.array_equal(z['pairs'][j],prior['pairs'][k]) and np.array_equal(z['pairs'][j],base['pairs'][k])
          for key in ['nu0','dnu','z0','temperature','neutral']:assert np.array_equal(z[key],prior[key]) and np.array_equal(z[key],a[key])
          ref=get(prior,'hi',k,n);l=get(base,'hi',k,n);hi=get(z,'hi',j,n);lo=get(z,'lo',j,n)
          flat[ref[0]]-=ref[1];flat[hi[0]]+=hi[1];En+=hi[2]-ref[2]
          def diff(q,r):return envelope(w,q[1],q[0],r[1],r[0])
          local.append(dict(n=n,parent=i,family=v['family'],pair=z['pairs'][j].tolist(),angular_only=diff(l,hi),replace=diff(ref,hi),frequency_embedded=diff(lo,hi),old_frequency=diff(l,ref),new_mass=float(z[f'hi_{j}_mass']),old_mass=float(prior[f'hi_{k}_mass']),new_m2=float(z[f'hi_{j}_m2']),old_m2=float(prior[f'hi_{k}_m2']),old_sha=sha(v['current']),base_sha=sha(v['angular1_order7'])))
        smallest=float(flat.min());gross=float(np.max(abs(flat)));assert smallest>=-1e-13*max(gross,1e-300)
        clamp=float(-flat[flat<0].sum());flat[flat<0]=0
        S=-(C+C.T);np.fill_diagonal(S,-S.sum(1));er=float(np.linalg.norm(x@S-En)/max(np.linalg.norm(En),1e-300));assert er<2e-9
        out[f'S{n}']=S;out[f'E{n}']=En
        for r in local:r.update(energy_row_relative=er,roundoff_clamp=clamp)
        rows+=local
      for k in ['mass','m2']:
        for j,i in enumerate(ids):out[k][i]=z[f'hi_{j}_{k}']
      np.savez_compressed(dest,**out)
    f=np.load(dest)
    if state!='state1329':
     for n in [8,16]:lift[f'{state}_{n}_L']=f[f'S{n}'];lift[f'{state}_{n}_x']=f[f'x{n}']
 np.savez_compressed(O/'LIFTED.npz',**lift)
 (D/'ANGULAR.json').write_text(json.dumps(dict(scope='State0 three already-refined parent indices only; order7 angular1 vs2 and actual current-block replacement. Other states byte-identical. No increased coverage.',rows=rows,new_sha=sha(D/'angular2/REFERENCE.npz'),other_states={st:sha(O/st/'EVENT.npz') for st in ['state886','state1773','state1329']}),indent=2,allow_nan=False)+'\n')
 print(rows,flush=True)
if __name__=='__main__':main()
