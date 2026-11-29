"""Frozen-time exact pair maps with ACTUAL REC temperature history and native proxy rates.
This is not physical photon COM nor source-calibrated angular redistribution."""
from pathlib import Path
import sys,hashlib,json
import numpy as np
from scipy.linalg import expm
D=Path(__file__).resolve().parent;R=Path.home()/'Downloads/htt_r109_original_rec';sys.path.insert(0,str(R/'src'))
from full_bianchi_hyrec.recoil.original_hyrec_native import populate_original_hyrec_diffusion,build_native_diffusion_network
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 src=R/'research/rec_history_thermo_20261024/inputs/two_photon_tables.dat';tab=np.loadtxt(src);print('table',tab.shape)
 rec=R/'research/r118c4y_physical_owner';f=rec/'physical_updated.npz';data=np.load(f);print('keys',data.files);u=data['u'];T=data['y'][:,1]*3000
 ix=np.linspace(0,len(T)-1,9,dtype=int);temps=T[ix];nets=[build_native_diffusion_network(populate_original_hyrec_diffusion(tab,float(t))) for t in temps]
 G=[n.generator_s_inv for n in nets];p=nets[0].equilibrium_proxy.copy();p/=p.sum();energy=nets[0].energy_eV
 # Use centered energy to avoid subtracting ~10 eV proxy mass. Dimensionless native population; time horizon chosen from rates.
 ec=energy-energy[40];x=p*(1+.3*np.tanh(ec/max(abs(ec))));x/=x.sum()
 edges=[(i,j) for i in range(len(x)) for j in range(i+1,len(x)) if G[0][i,j]+G[0][j,i]>0];assert len(edges)==80
 dt=.2/max(np.max(-np.diag(a)) for a in G)
 def pair(v,Q,i,j,h):
  a=Q[j,i];b=Q[i,j];s=a+b
  if s==0:return 0.
  flux=(a*v[i]-b*v[j])*(-np.expm1(-s*h))/s
  v[i]-=flux;v[j]+=flux
  return flux*(ec[j]-ec[i])
 def march(nsub):
  v=x.copy();heat=0.;mins=[v.min()];history=[v.copy()]
  for Q in G:
   for _ in range(nsub):
    for i,j in edges:heat+=pair(v,Q,i,j,dt/(2*nsub))
    for i,j in reversed(edges):heat+=pair(v,Q,i,j,dt/(2*nsub))
   mins.append(v.min());history.append(v.copy())
  return v,heat,min(mins),np.array(history)
 ref=x.copy()
 for Q in G:ref=expm(dt*Q)@ref
 rows=[]
 for k in [1,2,4,8,16,32]:
  v,w,m,hist=march(k);rows.append(dict(substeps=k,l1_error=float(abs(v-ref).sum()),number_defect=float(abs(v.sum()-1)),min_population=float(m),energy_ledger_defect=float(abs(ec@(v-x)-w)),signed_proxy_energy=float(w)))
  assert m>=0 and abs(v.sum()-1)<1e-13 and abs(ec@(v-x)-w)<1e-13
 assert rows[-1]['l1_error']<rows[0]['l1_error']/100
 out=dict(table_sha=sha(src),history_sha=sha(f),temperature_K=temps.tolist(),indices=ix.tolist(),dt_s=dt,steps=len(G),edges=len(edges),rows=rows,scope='controlled finite native-proxy dynamics with bath rates evaluated at actual REC history samples; chosen microscopic step, not cosmological retarded time or physical photon COM')
 (D/'LIVE_GRAPH.json').write_text(json.dumps(out,indent=2)+'\n');np.savez_compressed(D/'LIVE_GRAPH.npz',temperatures=temps,G=G,energy=energy,x=x,ref=ref,final=v,history=hist);print(json.dumps(out,indent=2))
if __name__=='__main__':main()
