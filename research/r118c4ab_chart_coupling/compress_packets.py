"""Reuse exact htt_base R142 positive packet compressor on actual chart remaps."""
from pathlib import Path
import subprocess,hashlib,json,types
import numpy as np
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4aa_calibrated_source';H=Path.home()
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 repo=H/'Dropbox/bianchi/htt_base';rev='638b17790541fae5ee2e7ec5fde9e00593f64190';path='htt/src/common/conservative_spectral_packets.py'
 raw=subprocess.check_output(['git','-C',str(repo),'show',rev+':'+path]);digest=hashlib.sha256(raw).hexdigest();assert digest=='56f37eab916531859c27405392a7a1a0f62dfe0826bf7ad7ac3731db078306a5'
 m=types.ModuleType('htt_r142_packet');exec(compile(raw,path,'exec'),m.__dict__)
 z=np.load(D/'REMAP.npz');r=json.loads((D/'REMAP.json').read_text());rows=[]
 for row in r['rows']:
  tag=f"{row['source']}_{row['target']}_{row['n']}";x=z[tag+'_coords'];n=z[tag+'_new']
  a=np.load(Y/row['source']/'INTEGRATED.npz');b=np.load(Y/row['target']/'INTEGRATED.npz');edges=np.unique(np.r_[x[0],b['bounds'].ravel()*float(b['dnu'])/float(a['dnu']),x[-1]])
  y,w=m.compress(x,n,edges,2);assert np.min(w)>=0
  errors=[]
  for k in [0,1,2]:
   target=np.dot(n,x**k);got=np.dot(w,y**k);scale=np.sum(abs(n*x**k));errors.append(float(abs(got-target)/max(scale,1e-300)))
  assert max(errors)<1e-13
  rows.append(dict(tag=tag,positive_input=int(np.sum(n>0)),compressed=len(y),error_N_E_E2=errors))
 (D/'COMPRESSION.json').write_text(json.dumps(dict(rows=rows,htt_commit=rev,htt_path=path,htt_sha=digest,remap_sha=sha(D/'REMAP.npz'),scope='exact htt R142 order2 packet compression of positive represented nodal mass per physical interval, not reconstruction of continuum'),indent=2)+'\n')
 print([(v['tag'],v['positive_input'],v['compressed'],max(v['error_N_E_E2'])) for v in rows])
if __name__=='__main__':main()
