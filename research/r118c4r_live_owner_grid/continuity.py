"""Controlled external-fluid owner with initial Gauss consistency and continuity evolution."""
from pathlib import Path
import numpy as np,subprocess as sp,tempfile,json,hashlib
D=Path(__file__).resolve().parent;B=D.parents[1]/'_rustcore';P=D.parent/'r118c4n_rei_stage_owner'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
s=(D/'owner.rs').read_text()
def ch(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
ch('1e-3*g.h*g.h*x.z','3.0*x.z')
ch('let z=if self.controlled{x.z}else{0.};','let z=if self.controlled{0.1*(x.z-1.)}else{0.};')
ch('return Ok(X{idx:j,z:x.z+du*(self.p+0.2*x.z+0.1*mid.s[0])})','let sig=bianchi_rustcore::kinetic::memory_mixture::stf_matrix(mid.s);let contract=0.4*sig[(0,0)]+0.3*sig[(1,1)]+0.3*sig[(2,2)];return Ok(X{idx:j,z:x.z*(-du*(4.+contract)).exp()})')
ch('let s=o.initial(1./21.,','let mut s=o.initial(1./21.,')
ch('Ok((s,X{idx:0,z:if ctrl{p}else{0.}}))','if ctrl{let den=1.-s.geometry.s.iter().map(|v|v*v).sum::<f64>()/6.;s.geometry.h=(s.geometry.h*s.geometry.h+3.*(1.+p)/den).sqrt();}\n Ok((s,X{idx:0,z:if ctrl{1.+p}else{0.}}))')
ch('for c in 0..2{t.controlled=c==1;','for c in 1..2{t.controlled=c==1;')
(D/'continuity.rs').write_text(s)
def main():
 with tempfile.TemporaryDirectory(prefix='c4r_continuity_') as tmp:
  exe=Path(tmp)/'continuity';lib=B/'target/release/deps/libbianchi_rustcore.rlib';cmd=['rustc','--edition=2021','-C','opt-level=2','--extern',f'bianchi_rustcore={lib}','-L',f'dependency={lib.parent}',str(D/'continuity.rs'),'-o',str(exe)];sp.run(cmd,check=True,timeout=120)
  raw=sp.check_output([str(exe),*[str(P/(t+'_stage.csv')) for t in ['base','H+0.01','H-0.01']]],text=True,timeout=120);bs=sha(exe)
 a={}
 for line in raw.splitlines():
  z=line.split(',');a[float(z[1]),int(z[2]),z[3]]=np.array(list(map(float,z[4:])))
 rows=[]
 for ep in [.001,.0003,.0001]:
  for k in range(5):
   b=a[ep,k,'base'];p=a[ep,k,'plus'];m=a[ep,k,'minus'];x=a[ep,k,'chain'];fd=(p[3:]-m[3:])/(2*ep);d=x[3:];bl={'logH':slice(0,1),'shear':slice(1,6),'coframe':slice(6,15),'sky':slice(15,-1),'external':slice(-1,None)}
   r=dict(eps=ep,step=k,base_constraint=float(b[2]),constraint_secant=float((p[2]-m[2])/(2*ep)),determinant_secant=float((p[1]-m[1])/(2*ep)),blocks={key:dict(norm=float(np.linalg.norm(fd[v])),relative=float(np.linalg.norm((d-fd)[v])/max(np.linalg.norm(fd[v]),1e-300))) for key,v in bl.items()})
   rows.append(r)
 assert max(abs(r['base_constraint']) for r in rows if r['step']==0)<1e-12
 np.savez_compressed(D/'CONTINUITY.npz',**{f'{ep:g}_{k}_{tag}':v for (ep,k,tag),v in a.items()})
 (D/'CONTINUITY.json').write_text(json.dumps(dict(rows=rows,binary_sha=bs,source_sha=sha(D/'continuity.rs'),scope='controlled external anisotropic stress with rho prime=-rho(4+Sigma:P/rho), exact Gauss initialization, prescribed closure and actual native owner; not physical REI feedback'),indent=2,allow_nan=False)+'\n')
 print(json.dumps([r for r in rows if r['step'] in [0,4]],indent=2))
if __name__=='__main__':main()
