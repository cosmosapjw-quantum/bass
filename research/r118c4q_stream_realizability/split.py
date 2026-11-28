"""Complete source split: stream, tilted collision, native harmonic increment projection, stream."""
from pathlib import Path
import numpy as np,subprocess as sp,tempfile,json,hashlib
from study import m,sha,rel
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore'
def prepare():
 s=(D/'native.rs').read_text();s=s[:s.index('fn main()')]
 s+=r'''
fn stokes_delta(vals:&[f64],n:&[f64])->[f64;3]{
 let th=n[2].clamp(-1.,1.).acos();let ph=n[1].atan2(n[0]);
 let t=[th.cos()*ph.cos(),th.cos()*ph.sin(),-th.sin()];let p=[-ph.sin(),ph.cos(),0.];
 let mul=|a:[f64;3],b:[f64;3]|(0..3).map(|i|(0..3).map(|j|a[i]*vals[3*i+j]*b[j]).sum::<f64>()).sum::<f64>();
 [vals[0]+vals[4]+vals[8],mul(t,t)-mul(p,p),2.*mul(t,p)]
}
fn main()->Result<(),String>{
 let path=std::env::args().nth(1).ok_or("delta input")?;
 let raw=std::fs::read_to_string(path).map_err(|e|e.to_string())?;
 let rows=raw.lines().map(|l|l.split(',').map(str::parse::<f64>).collect::<Result<Vec<_>,_>>()).collect::<Result<Vec<_>,_>>().map_err(|e|e.to_string())?;
 let h=LieHierarchy::new(4,true,4.)?;let sht=bianchi_rustcore::kinetic::spin_sht::SpinSht::new(4,8,16)?;
 for c in 0..2{
  let mut s=sky(0.)?;let mut ds=h.zero_state();ds[0][index(2,0)]=C64::new(0.1,0.);for j in [1,2]{ds[j][index(2,0)]=C64::new(0.02,0.);}
  let l=node(c,0,0.);let r=node(c,1,0.);let (mut y,mut dy,_)=tangent(&h,&s.coefficients,&ds,&l,&r);
  let mut z=[Vec::new(),Vec::new(),Vec::new()];let mut dz=[Vec::new(),Vec::new(),Vec::new()];
  for j in 0..sht.len(){let row=&rows[c*sht.len()+j];let n=&sht.grid.ehat[3*j..3*j+3];let a=stokes_delta(&row[..9],n);let b=stokes_delta(&row[9..],n);for k in 0..3{z[k].push(a[k]);dz[k].push(b[k]);}}
  let z=sht.from_stokes(&z[0],&z[1],&z[2]);let dz=sht.from_stokes(&dz[0],&dz[1],&dz[2]);
  y=ax(&y,&z.to_vec(),1.);dy=ax(&dy,&dz.to_vec(),1.);
  let mut rr=r.clone();rr.eta+=r.eta-l.eta;
  let (y,dy,ct)=tangent(&h,&y,&dy,&r,&rr);s.coefficients=y;emit(c,0.,2,ct,&s.photons()?);s.coefficients=dy;emit(c,0.,3,ct,&s.photons()?);
  for p in [0.,0.001,-0.001,0.0001,-0.0001,0.00001,-0.00001]{
   let l=node(c,0,p);let r=node(c,1,p);let mut s=sky(p)?;s.stream(&l,&r)?;let b=s.photons()?;let mut a=b.clone();let v=.15*c as f64;scatter_with(&mut a,0.3+0.1*p,[v+0.12*p,-0.3*v+0.03*p,0.07*p],CollisionScheme::Sdirk2)?;s.absorb_delta(&b,&a)?;
   let mut rr=r.clone();rr.eta+=r.eta-l.eta;assert_eq!(ct,count(&h,&r,&rr));s.stream(&r,&rr)?;emit(c,p,0,ct,&s.photons()?);
  }
 }
 Ok(())
}
'''.replace('let v=.15*c','let v=0.15*c')
 (D/'split.rs').write_text(s)
def main():
 prepare();a=np.load(D/'SCREENS.npz');data=[]
 for c in [0,1]:
  z=a[f'{c}_+0_0'];n=z[:,:3];w=z[:,3];X=a[f'{c}_+0_2'][:,4:].reshape(-1,3,3);dX=a[f'{c}_+0_3'][:,4:].reshape(-1,3,3);v=.15*c
  Y,dY=m.cell(n,w,X,dX,.3,.1,np.array([v,-.3*v,0.]),np.array([.12,.03,.07]));data.extend(np.c_[(Y-X).reshape(-1,9),(dY-dX).reshape(-1,9)])
 with tempfile.TemporaryDirectory(prefix='c4q_split_') as tmp:
  exe=Path(tmp)/'split';inp=Path(tmp)/'delta.csv';np.savetxt(inp,np.array(data),delimiter=',',fmt='%.17e')
  lib=B/'target/release/deps/libbianchi_rustcore.rlib';cmd=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'split.rs'),'-o',str(exe)];sp.run(cmd,check=True,timeout=120);raw=sp.check_output([str(exe),str(inp)],text=True,timeout=60)
  meta=dict(binary_sha=sha(exe),input_sha=sha(inp),source_sha=sha(D/'split.rs'),projection_source_sha=sha(B/'src/homogeneous_sky/field.rs'))
 a={}
 for l in raw.splitlines():
  z=l.split(',');k=(int(z[0]),float(z[1]),int(z[2]));a.setdefault(k,[]).append([float(v) for v in z[5:]])
 a={k:np.array(v) for k,v in a.items()};rows=[]
 for c in [0,1]:
  Y=a[c,0.,2][:,4:];dY=a[c,0.,3][:,4:];primal=rel(Y,a[c,0.,0][:,4:]);tests=[]
  for ep in [.001,.0001,.00001]:tests.append(dict(eps=ep,relative=rel((a[c,ep,0][:,4:]-a[c,-ep,0][:,4:])/(2*ep),dY)))
  row=dict(case=c,primal=primal,tests=tests);assert primal<1e-12 and min(t['relative'] for t in tests)<1e-6;rows.append(row)
 np.savez_compressed(D/'SPLIT.npz',**{f'{c}_{p:+g}_{j}':v for (c,p,j),v in a.items()})
 (D/'SPLIT.json').write_text(json.dumps(dict(rows=rows,meta=meta,scope='prescribed source streaming-collision-projection-stream split; not live owner or Einstein geometry evolution'),indent=2,allow_nan=False)+'\n');print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
