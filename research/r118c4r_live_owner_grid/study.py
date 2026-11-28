from pathlib import Path
import numpy as np,subprocess as sp,tempfile,json,hashlib,time
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore';P=D.parent/'r118c4n_rei_stage_owner'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(x):return float(np.linalg.norm(x))
def main():
 with tempfile.TemporaryDirectory(prefix='c4r_bass_') as tmp:
  cmd=['cargo','build','--release','--lib','--locked','--offline'];r=sp.run(cmd,cwd=B,capture_output=True,text=True,timeout=180);(D/'BUILD.log').write_text(r.stdout+r.stderr);r.check_returncode()
  lib=B/'target/release/deps/libbianchi_rustcore.rlib';meta={};raw={}
  for name in ['owner','grid']:
   exe=Path(tmp)/name;cmd=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/(name+'.rs')),'-o',str(exe)];sp.run(cmd,check=True,timeout=120)
   args=[str(P/(t+'_stage.csv')) for t in ['base','H+0.01','H-0.01']] if name=='owner' else []
   raw[name]=sp.check_output([str(exe),*args],text=True,timeout=120);meta[name]=dict(source_sha=sha(D/(name+'.rs')),binary_sha=sha(exe))
 meta['tables']={t:sha(P/(t+'_stage.csv')) for t in ['base','H+0.01','H-0.01']};meta['owner_sha']=sha(B/'src/kinetic/owned_thomson.rs')
 a={};rows=[]
 for line in raw['owner'].splitlines():
  z=line.split(',');a[int(z[0]),float(z[1]),int(z[2]),z[3]]=np.array(list(map(float,z[4:])))
 for c in [0,1]:
  for ep in ([.01,.003,.001] if c==0 else [.001,.0003,.0001]):
   for k in range(1,5):
    z=a[c,ep,k,'chain'];p=a[c,ep,k,'plus'];m=a[c,ep,k,'minus'];base=a[c,ep,k,'base'];d=z[3:];fd=(p[3:]-m[3:])/(2*ep)
    bl={'logH':slice(0,1),'shear':slice(1,6),'coframe':slice(6,15),'sky':slice(15,-1),'external':slice(-1,None)}
    res={key:dict(norm=norm(fd[v]),absolute=norm((d-fd)[v]),relative=norm((d-fd)[v])/max(norm(fd[v]),1e-300)) for key,v in bl.items()}
    rows.append(dict(case=c,eps=ep,step=k,blocks=res,determinant_tangent=float((p[1]-m[1])/(2*ep)),constraint_secant=float((p[2]-m[2])/(2*ep)),base_constraint=float(base[2])))
 # Grid actual native collision on arbitrary direction unit unpolarized rays.
 b={};native={}
 for line in raw['grid'].splitlines():
  z=line.split(',')
  if z[0]=='native':native[int(z[1])]=np.array(list(map(float,z[2:]))).reshape(-1,2);continue
  b[int(z[0]),int(z[1])]=np.array(list(map(float,z[2:])))
 grid=[]
 for c in [0,1,2]:
  ref=b[c,3][7:];refnorm=norm(ref);z=b[c,0][7:].copy().reshape(-1,2);z[0,0]+=np.sqrt(4*np.pi);parity=norm(z-native[c])/norm(native[c])
  for k in range(4):
   v=b[c,k];grid.append(dict(case=c,grid=k,rays=int(v[0]),collision_seconds=v[1],projection_seconds=v[2],energy=v[3],min_intensity=v[4],min_eigen=v[5],screen_leak=v[6],relative=norm(v[7:]-ref)/max(refnorm,1e-300),native_projection_parity=parity))
 np.savez_compressed(D/'OWNER.npz',**{f'{c}_{ep:g}_{k}_{t}':v for (c,ep,k,t),v in a.items()})
 np.savez_compressed(D/'GRID.npz',**{f'{c}_{k}':v for (c,k),v in b.items()},**{f'native_{c}':v for c,v in native.items()})
 (D/'RESULT.json').write_text(json.dumps(dict(owner=rows,grid=grid,meta=meta,scope='actual native step_external numerical chain of four state/parameter secants, table mode and separate controlled geometry-dependent external state; actual rotated union collision on unpolarized native rays and pointwise spin projection, no production merge'),indent=2,allow_nan=False)+'\n')
 print(json.dumps(dict(terminal=[x for x in rows if x['step']==4],grid=grid),indent=2))
if __name__=='__main__':main()
