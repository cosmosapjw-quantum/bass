"""Independent central pair graph/energy norm diagnostics: don't identify signed goal with physical operator."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path(__file__).resolve().parent;P=D.parent/'r118c4ao_coarse_dual';A=D.parent/'r118c4am_signed_pairs'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def measure(a,n,i,kind):
 N=len(a[f'x{n}']) if f'x{n}' in a else None
 if kind=='old':
  t=a[f'ptr{n}'];s=slice(t[i],t[i+1]);return a[f'edges{n}'][s],a[f'values{n}'][s],a[f'parentE{n}'][i],float(a['mass'][i]),float(a['m2'][i])
 return a[f'{kind}_{i}_{n}_edges'],a[f'{kind}_{i}_{n}_values'],a[f'{kind}_{i}_{n}_E'],float(a[f'{kind}_{i}_mass']),float(a[f'{kind}_{i}_m2'])
def compare(a,b,N):
 p=np.zeros(N*N);q=np.zeros_like(p);p[a[0]]=a[1];q[b[0]]=b[1]
 return dict(edge_L1_relative=float(abs(p-q).sum()/abs(p).sum()),energy_row_L1_relative=float(abs(a[2]-b[2]).sum()/abs(a[2]).sum()),mass_relative=float(abs(a[3]-b[3])/abs(a[3])),jump2_relative=float(abs(a[4]-b[4])/abs(a[4])))
def main():
 rows=[];hold=[];binding={}
 for name in ['state0','state886','state1773','state1329']:
  f=(P if name=='state1329' else A)/'joint'/name/'EVENT.npz';b=D/'base'/name/'REFERENCE.npz';a=np.load(f);z=np.load(b);i=int(np.flatnonzero(z['indices']==450)[0]);assert np.array_equal(z['pairs'][i],[8,8]);binding[name]=dict(old_sha=sha(f),new_sha=sha(b))
  for n in [8,16]:
   N=len(a[f'x{n}']);old=measure(a,n,450,'old');new=measure(z,n,i,'hi');low=measure(z,n,i,'lo')
   rows.append(dict(state=name,n=n,edge_share=float(old[1].sum()/a[f'values{n}'].sum()),jump2_share=float(old[4]/a['m2'].sum()),old_new=compare(old,new,N),low_high=compare(new,low,N)))
   if name=='state1329':
    v={'base':new}
    for lane in ['frequency15','tail12','angular2_tail12']:
     raw=D/lane/'REFERENCE.npz';q=np.load(raw);assert q['indices'].tolist()==[450];v[lane]=measure(q,n,0,'hi');binding[lane]=sha(raw)
    hold.append(dict(n=n,frequency15=compare(v['base'],v['frequency15'],N),cutoff12=compare(v['base'],v['tail12'],N),angular2=compare(v['tail12'],v['angular2_tail12'],N)))
 j=dict(scope='central parent450 full edge and energy-row norms independent of signed directional error; finite rule discrepancies not rigorous tail bounds',rows=rows,holdout=hold,bindings=binding)
 (D/'CENTRAL_GROSS.json').write_text(json.dumps(j,indent=2,allow_nan=False)+'\n');print(j,flush=True)
if __name__=='__main__':main()
