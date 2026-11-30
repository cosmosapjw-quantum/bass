from pathlib import Path
import numpy as np,math,json,sys,hashlib
from scipy.constants import c
D=Path(__file__).resolve().parent;P=D.parent/'r118c4ap_nested_rule';Q=D.parent/'r118c4ao_coarse_dual';A=D.parent/'r118c4am_signed_pairs'
def load(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def co(name):return (Q if name=='state1329' else A)/'angular'/name/'EVENT.npz'
def pools():
 (D/'pools').mkdir()
 for r in load(P/'SELECTION.json')['rows']:
  name=r['state'];z=np.load(P/'nested'/name/'NESTED.npz');ids=[int(p) for p,ij in zip(z['indices'],z['pairs']) if p in r['selected'] and ij[0]!=ij[1]][:8];assert len(ids)==8
  prior=load(P/'pools'/f'{name}.json');put(D/'pools'/f'{name}.json',dict(indices=ids,state=prior['state'],prior_selection_sha=sha(P/'SELECTION.json'),coarse_sha=sha(co(name))))
def pair(a,n,i):
 t=a[f'ptr{n}'];s=slice(t[i],t[i+1]);return a[f'edges{n}'][s],a[f'values{n}'][s],a[f'parentE{n}'][i]
def bp(a,n,i,lane='hi'):return a[f'{lane}_{i}_{n}_edges'],a[f'{lane}_{i}_{n}_values'],a[f'{lane}_{i}_{n}_E']
def con(v,w):return math.fsum(v[1]*w[v[0]])
def main():
 arr={};rows=[];work=[];outdir=D/'mixed';outdir.mkdir()
 prior=load(P/'SELECTION.json')
 for r in prior['rows']:
  name=r['state'];a=dict(np.load(co(name)));b=dict(np.load(P/'nested'/name/'NESTED.npz'));q=D/'breakpoint'/name/'BREAKPOINT.npz';d=dict(np.load(q));pool=load(D/'pools'/f'{name}.json');assert np.array_equal(d['indices'],pool['indices']) and np.array_equal(d['pairs'],a['pairs'][d['indices']])
  assert all(np.array_equal(a[k],d[k]) for k in ['nu0','dnu','z0','temperature','neutral'])
  sel=set(r['selected']);bd={int(p):i for i,p in enumerate(b['indices'])};dd={int(p):i for i,p in enumerate(d['indices'])};assert set(dd)<=sel;result={};work.append(dict(state=name,old=b['work'][[bd[i] for i in dd]].sum(0).tolist(),new=d['work'].sum(0).tolist()))
  for n in [8,16]:
   N=len(a[f'x{n}']);flat=np.zeros(N*N);E=np.zeros(N)
   for i in range(len(a['pairs'])):
    edge,val,ee=bp(d,n,dd[i]) if i in dd else bp(b,n,bd[i]) if i in sel else pair(a,n,i)
    flat[edge]+=val;E+=ee
   S=flat.reshape(N,N);S=-(S+S.T);np.fill_diagonal(S,-S.sum(1));x=a[f'x{n}'];assert np.linalg.norm(x@S-E)<2e-9*max(np.linalg.norm(E),1e-300);assert np.max(S-np.diag(S.diagonal()))<=0
   result.update({f'x{n}':x,f'S{n}':S,f'E{n}':E})
   if name!='state1329':arr.update({f'{name}_{n}_L':S,f'{name}_{n}_x':x})
  result.update({k:a[k] for k in ['nu0','dnu','z0','temperature','neutral','pairs']})
  for k in ['mass','m2']:
   v=a[k].copy()
   for i in sel:v[i]=d[f'hi_{dd[i]}_{k}'] if i in dd else b[f'hi_{bd[i]}_{k}']
   result[k]=v
  (outdir/name).mkdir();np.savez_compressed(outdir/name/'EVENT.npz',**result);rows.append(dict(state=name,replaced=sorted(dd),selected=sorted(sel),mixed_sha=sha(outdir/name/'EVENT.npz'),breakpoint_sha=sha(q),prior_nested_sha=sha(P/'nested'/name/'NESTED.npz')))
 np.savez_compressed(outdir/'LIFTED.npz',**arr);put(D/'MIXED.json',dict(rows=rows,work=work,lift_sha=sha(outdir/'LIFTED.npz'),scope='8 predetermined off-diagonal nested blocks per state replaced; no fine graph consumed'))
def validate():
 j=load(D/'MIXED.json');rows=[];summ=[]
 for r in j['rows']:
  name=r['state'];a=dict(np.load(co(name)));b=dict(np.load(P/'nested'/name/'NESTED.npz'));d=dict(np.load(D/'breakpoint'/name/'BREAKPOINT.npz'));f=dict(np.load((Q if name=='state1329' else A)/'joint'/name/'EVENT.npz'));m=dict(np.load(D/'mixed'/name/'EVENT.npz'));old=dict(np.load(P/'mixed'/name/'EVENT.npz'));bd={int(p):i for i,p in enumerate(b['indices'])}
  for n in [8,16]:
   z=np.load(Q/f'WEIGHT_{n}.npz');W=z['W_hold'] if name=='state1329' else z['W'][int(np.flatnonzero(z['state_names']==name)[0])];N=len(z['x']);w=np.zeros(N*N);den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral']);ii,jj=z['edge_i'],z['edge_j'];w[ii*N+jj]=W/den
   for k,i in enumerate(d['indices']):
    fine=con(pair(f,n,i),w);c0=con(pair(a,n,i),w);h0=con(bp(b,n,bd[i]),w);l0=con(bp(b,n,bd[i],'lo'),w);h=con(bp(d,n,k),w);l=con(bp(d,n,k,'lo'),w);ij=d['pairs'][k]
    rows.append(dict(state=name,n=n,parent=int(i),pair=ij.tolist(),family='core' if ij[1]<17 else 'wing',fine_coarse=fine-c0,old_high_coarse=h0-c0,new_high_coarse=h-c0,old_embed=h0-l0,new_embed=h-l,old_defect=fine-h0,new_defect=fine-h))
   delta=lambda t:math.fsum(-(f[f'S{n}'][ii,jj]-t[f'S{n}'][ii,jj])*w[ii*N+jj])
   summ.append(dict(state=name,n=n,old_remaining=delta(old),new_remaining=delta(m),coarse_gap=delta(a)))
 put(D/'VALIDATION.json',dict(rows=rows,summary=summ,mixed_sha=sha(D/'MIXED.json')))
if __name__=='__main__':{'pool':pools,'assemble':main,'validate':validate}[sys.argv[1]]()
