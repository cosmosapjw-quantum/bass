import numpy as np, pathlib, hashlib,json
d=pathlib.Path('rust/bass_rec_owner/data/rec_autonomous')
q=pathlib.Path('research/bass_axial_native_20261202');base=pathlib.Path('research/r118c4bd_two_lane_20261202')
c=299792458.
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
out={}
for m in [8,16]:
 p=d/f'graph{m}.bin';r=np.fromfile(p,dtype='<f8');M,N=map(int,r[:2]);x=r[2:2+N];offset=2+N
 for label in ['old','new']:
  blob=[]; rec=[]
  for st in ['state1773','state886','state0']:
   f=base/f'graphs_{label}'/st/'EVENT.npz';z=np.load(f)
   assert np.array_equal(x,z[f'x{m}'])
   i=[i for i in range(M) if r[offset+i*(3+N*N)]==float(z['temperature'])]
   assert len(i)==1;i=i[0];b=offset+i*(3+N*N)
   assert r[b+1]==float(z['nu0']) and r[b+2]==float(z['dnu'])
   den=float(z['z0'])*8*np.pi*float(z['nu0'])**2*float(z['dnu'])/c**3*float(z['neutral'])
   a=-z[f'S{m}']/den;np.fill_diagonal(a,0)
   assert np.array_equal(a,a.T) and a.min()>=0
   orig=r[b+3:b+3+N*N].reshape(N,N)
   ii,jj=np.nonzero(np.triu(a!=orig,1))
   blob.extend([i,r[b],r[b+1],r[b+2],len(ii)])
   blob.extend(np.stack([ii,jj,a[ii,jj]],axis=1).ravel())
   rec.append({'state':st,'source':str(f),'source_sha256':sha(f),'state_index':i,'changed_edges':len(ii),'max_delta':float(np.max(np.abs(a-orig))),'relative_l1':float(np.sum(abs(a-orig))/np.sum(orig))})
  path=d/f'bass_delta_{m}_{label}.bin'
  np.asarray([M,N,3,*blob],dtype='<f8').tofile(path)
  out[f'{m}_{label}']={'base_sha256':sha(p),'delta_sha256':sha(path),'bytes':path.stat().st_size,'states':rec}
(q/'GRAPH_DELTA.json').write_text(json.dumps(out,indent=2)+'\n')
print(json.dumps(out,indent=1))
