"""Selection has no fine graph/label input. Reference consumption in separate script."""
import numpy as np,math,json,hashlib,sys
from pathlib import Path
from scipy.constants import c
D=Path(__file__).resolve().parent;P=D.parent/'r118c4am_signed_pairs';sys.path.insert(0,str(D.parent/'r118c4an_robust_pairs'))
from robust import solve,upper
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load(p):return json.loads(p.read_text())
def put(p,v):p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def contract(a,b,n,W,ii,jj):
 N=len(a[f'x{n}']);assert np.array_equal(a['pairs'],b['pairs']) and np.array_equal(a[f'x{n}'],b[f'x{n}'])
 den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral']);assert all(np.array_equal(a[k],b[k]) for k in ['z0','nu0','dnu','neutral','temperature'])
 w=np.zeros(N*N);w[ii*N+jj]=W/den
 # contract each sparse parent independently
 v=[]
 for i in range(len(a['pairs'])):
  e0,v0=upper(a,n,i);e1,v1=upper(b,n,i);v.append(math.fsum(v1*w[e1])-math.fsum(v0*w[e0]))
 return np.array(v)
def main():
 names=['state0','state886','state1773','state1329'];ws={n:dict(np.load(D/f'WEIGHT_{n}.npz')) for n in [8,16]};rows=[];arr={}
 for name in names:
  low=D/'low'/name/'EVENT.npz';co=(D if name=='state1329' else P)/'angular'/name/'EVENT.npz';a,b=map(lambda p:dict(np.load(p)),[low,co]);vec=[];den=[]
  for n in [8,16]:
   w=ws[n];W=w['W_hold'] if name=='state1329' else w['W'][int(np.flatnonzero(w['state_names']==name)[0])];eta=contract(a,b,n,W,w['edge_i'],w['edge_j']);scale=max(abs(math.fsum(eta)),1e-3*math.fsum(abs(eta)),1e-300);vec.append(eta/scale);den.append(scale);arr[f'{name}_{n}_pilot_eta']=eta
  V=np.array(vec);ids,r=solve(V,32);rows.append(dict(state=name,selected=ids.tolist(),normalizers=den,selection=r,low_sha=sha(low),coarse_sha=sha(co)))
 np.savez_compressed(D/'PILOT_ETA.npz',**arr);put(D/'SELECTION.json',dict(scope='selection only uses low/coarse compiled kernels, coarse-only dual and physical source history; four states',rows=rows,weights={str(n):sha(D/f'WEIGHT_{n}.npz') for n in [8,16]},raw_sha=sha(D/'PILOT_ETA.npz')))
 print([(r['state'],r['selection']['final']) for r in rows],flush=True)
if __name__=='__main__':main()
