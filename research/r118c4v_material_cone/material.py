"""Material partial-coordinate native probes, last-step advance secants and ledger conditioning."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';U=D.parent/'r118c4u_live_direction';ld=np.longdouble
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def norm(a):return float(np.sqrt(np.sum(abs(a)**2,dtype=ld)))
def rel(a,b):return norm(a-b)/max(norm(b),1e-300)
def main():
 build=json.loads((D/'BUILD.json').read_text());assert build['exit']==0 and all(build['parity'].values()) and build['instrumented_sha']==sha(D/'instrumented.rs')
 log=(D/'NATIVE.log').read_text().splitlines();r={}
 for l in log:
  if l.startswith('PROBE,'):
   z=l.split(',');r[z[1],float(z[2])]=np.array(z[3:],dtype=ld)
 errors=[x for x in log if x.startswith(('PROBE_ERROR,','ADVANCE_ERROR,'))]
 base=r['base',0.];a=np.genfromtxt(E/'base_external.csv',names=True,delimiter=',',dtype=ld)[-1];nh=a['nh_m3'];rho0=3*ld('299792458')**2*ld('2.1842852410855023e-18')**2/(8*ld(np.pi)*ld('6.67430e-11'));fac=nh*ld('1.602176634e-19')/rho0;f=ld('.2454')/(4*(1-ld('.2454')));chi=np.array([ld('13.598434599702'),f*ld('24.587389011'),f*(ld('24.587389011')+ld('54.41776'))]);fields=['Pxx','Pyy','Pzz','Pxy','Pxz','Pyz'];ix=[9,12,13,14,15,16,17,10,11]
 expected={};rows=[];arr={'base':base,'fac':np.array(fac)}
 for tag in ['H','HeII','thermal','primary','cool','dg','source','work']:
  j=np.zeros(9,dtype=ld)
  if tag=='H':j[0]=fac*chi[0]*base[18];j[7]=nh*base[18]
  elif tag=='HeII':j[0]=fac*chi[1]*base[19];j[7]=nh*f*base[19]
  elif tag=='thermal':j[0]=fac*base[2];j[1:4]=fac*base[2]*ld(2)/3
  elif tag in ['primary','cool','dg']:
   k={'primary':1,'cool':4,'dg':5}[tag];prefix={'primary':'prim','cool':'cool','dg':'spec'}[tag]
   j[0]=j[8]=fac*base[k];j[1:7]=fac*np.array([a[prefix+'_'+f] for f in fields],dtype=ld)
  elif tag=='source':j[0]=-fac*base[6]
  expected[tag]=j;arr[tag+'_expected']=j
  for ep in [.003,.001]:
   pp=r[tag,ep];mm=r[tag,-ep];fd=(pp-mm)/(2*ld(str(ep)));v=fd[ix];mask=j!=0;den=np.maximum(abs(j),ld('1e-300'));block={}
   for key,ii in [('rho',[0]),('pressure',list(range(1,7))),('ne',[7]),('photon',[8])]:
    aa=v[ii];bb=j[ii];block[key]=rel(aa,bb) if norm(bb)>0 else None
   row=dict(tag=tag,eps=ep,expected_norm=norm(j),relative=rel(v,j) if norm(j)>0 else None,max_zero_abs=float(np.max(abs(v[~mask]),initial=0)),blocks=block,ledger_identity_abs=float(abs(fd[9]-fac*(fd[8]-fd[7]))),trace_identity_abs=float(abs(sum(fd[12:15])-fac*(fd[1]+2*fd[2]+fd[4]+fd[5]))))
   rows.append(row);arr[f'{tag}_{ep:g}_fd']=fd;print(json.dumps(row),flush=True)
 # Source residual is independent of work: balance must be checked, not silently imposed.
 ids=[];av=[]
 for (tag,ep),x in r.items():
  ids.append(dict(tag=tag,eps=ep,identity_abs=float(abs(x[9]-fac*(x[8]-x[7]))),residual=float(x[8]),work=float(x[7])))
 for tag in ['H','thermal']:
  if ('advance_'+tag,.001) not in r or ('advance_'+tag,-.001) not in r:continue
  pp,mm=r['advance_'+tag,.001],r['advance_'+tag,-.001];fd=(pp-mm)/ld('.002');v=fd[ix];rho_work=-fac*fd[7];rho_res=fac*fd[8];row=dict(tag=tag,fd_external=v.astype(float).tolist(),fd_state=fd[18:21].astype(float).tolist(),rho_direct=float(v[0]),rho_work=float(rho_work),rho_residual=float(rho_res),rho_identity_abs=float(abs(v[0]-rho_work-rho_res)),trace_identity_abs=float(abs(sum(fd[12:15])-fac*(fd[1]+2*fd[2]+fd[4]+fd[5]))));av.append(row);arr['advance_'+tag+'_fd']=fd;print(json.dumps(row),flush=True)
 arr['expected']=np.stack(list(expected.values()));arr['probe_keys']=np.array([f'{k}:{p:g}' for k,p in r]);arr['probe_values']=np.array(list(r.values()))
 gap=rel(r['advance_base',0.][ix],base[ix]);out=dict(rows=rows,advance=av,advance_baseline_relative=gap,probe_count=len(r),errors=errors,ledger_checks=ids,source_sha=sha(E/'instrumented_bridge.rs'),native_log_sha=sha(D/'NATIVE.log'),build_sha=sha(D/'BUILD.json'),scope='native actual final accepted contribution eight coordinate columns, source-derived analytic local partials; final full interval advance two balanced gas directions at fixed captured geometry, finite secants only; ledger residual retained')
 assert len(r)==38 and not errors and gap<1e-12 and len(av)==2
 np.savez_compressed(D/'MATERIAL.npz',**arr);(D/'MATERIAL.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
if __name__=='__main__':main()
