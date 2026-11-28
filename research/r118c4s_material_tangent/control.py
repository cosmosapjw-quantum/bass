"""Separate high-signal validation of actual material derivatives, no gate relaxation."""
from pathlib import Path
import numpy as np,json,tempfile,subprocess as sp,hashlib
from study import cell,rel,stf,sha
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore';P=D.parent/'r118c4n_rei_stage_owner'
s=(D/'native.rs').read_text()
s=s.replace('for ep in [0.,0.01,-0.01,0.001,-0.001,0.0001,-0.0001]','for ep in [0.,0.1,-0.1,0.03,-0.03,0.01,-0.01]')
s=s.replace('let input=sky.photons()?;', 'sky.coefficients[0][index(2,0)]+=C64::new(0.15,0.);for j in [1,2]{sky.coefficients[j][index(2,0)]+=C64::new(-0.03,0.);}\n   let input=sky.photons()?;')
(D/'control.rs').write_text(s)
def main():
 with tempfile.TemporaryDirectory(prefix='c4s_control_') as tmp:
  exe=Path(tmp)/'ctrl';lib=B/'target/release/deps/libbianchi_rustcore.rlib';cmd=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'control.rs'),'-o',str(exe)];sp.run(cmd,check=True,timeout=120);raw=sp.check_output([str(exe),*[str(P/(x+'_stage.csv')) for x in ['base','H+0.01','H-0.01']]],text=True,timeout=120);bs=sha(exe)
 a={};amp={};geom={};rays={}
 for line in raw.splitlines():
  z=line.split(',');k,j=int(z[1]),int(z[2])
  if z[0]=='stage':a[k,j]=np.array(list(map(float,z[3:])))
  elif z[0]=='amp':amp[k,j]=float(z[3])
  elif z[0]=='geom':geom[k,j,float(z[3])]=np.array(list(map(float,z[5:])))
  else:rays.setdefault((k,j,float(z[3]),z[4]),[]).append(list(map(float,z[6:])))
 rays={k:np.array(v) for k,v in rays.items()};old=np.load(D/'STAGES.npz');rows=[]
 for k,j in a:
  gd=old[f'{k}_{j}_geometry_jvp'];gt=[dict(eps=ep,relative=rel((geom[k,j,ep]-geom[k,j,-ep])/(2*ep*amp[k,j]),gd)) for ep in [.1,.03,.01]]
  z=rays[k,j,0.,'input'];n=z[:,:3];w=z[:,3];X=z[:,4:].reshape(-1,3,3);C,J,_=cell(n,w,X,.2,.1);native=rays[k,j,0.,'control'][:,4:].reshape(-1,3,3)
  t=[]
  for ep in [.001,.0001]:
   fd=(rays[k,j,ep,'control'][:,4:]-rays[k,j,-ep,'control'][:,4:]).reshape(-1,3,3)/(2*ep);t.append(dict(eps=ep,relative=rel(fd,J)))
  row=dict(step=k,stage=j,geom_tests=gt,primal=rel(C,native),collision_tests=t,collision_norm=float(np.linalg.norm(J)))
  assert min(x['relative'] for x in gt)<1e-6 and min(x['relative'] for x in t)<1e-6 and row['primal']<1e-12
  rows.append(row)
 np.savez_compressed(D/'CONTROL.npz',**{f'geom_{k}_{j}_{ep:g}':v for (k,j,ep),v in geom.items()},**{f'ray_{k}_{j}_{ep:g}_{t}':v for (k,j,ep,t),v in rays.items()})
 (D/'CONTROL.json').write_text(json.dumps(dict(rows=rows,binary_sha=bs,source_sha=sha(D/'control.rs'),scope='actual source geometry directions amplified, fixed local stage; extra polarized anisotropic control for collision derivative, not actual full trajectory'),indent=2,allow_nan=False)+'\n');print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
