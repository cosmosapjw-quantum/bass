"""Select a new source cell in each topology using the previous native dual."""
import hashlib, json, sys
from pathlib import Path
import numpy as np
from scipy.constants import c
root=Path(__file__).resolve().parents[2]
d=Path(__file__).resolve().parent
parent=root/'research/r118c4bd_two_lane_20261202/parents/state0.json'
history=json.loads(parent.read_text())
exclude=set(history['excluded']+history['indices'])
assert len(exclude)==24
old=root/'research/r118c4am_signed_pairs'
ao=old/'angular/state0/EVENT.npz'
jo=old/'joint/state0/EVENT.npz'
a,b=(np.load(p) for p in (ao,jo))
dual=root/'research/r118c4bc_live_graph/final_dual'
den=float(b['z0'])*8*np.pi*float(b['nu0'])**2*float(b['dnu'])/c**3*float(b['neutral'])
inputs=[parent,ao,jo]
weights={}
for n in (8,16):
    p=dual/f'WEIGHT_{n}.npz';inputs.append(p)
    q=np.load(p)
    v=q['W'][np.flatnonzero(q['state_names']=='state0')[0]]
    N=len(b[f'x{n}'])
    weights[n]=np.zeros(N*N)
    weights[n][q['edge_i']*N+q['edge_j']]=v/den
scores=[]
for i,(j,k) in enumerate(b['pairs']):
    if i in exclude: continue
    fam='same' if j==k else 'wing' if k>=17 else 'core'
    vals=[]
    for n in (8,16):
        def edges(z):
            u=z[f'ptr{n}']; s=slice(u[i],u[i+1])
            return z[f'edges{n}'][s],z[f'values{n}'][s]
        ix,va=edges(a); iy,vb=edges(b)
        ids=np.union1d(ix,iy); diff=np.zeros(len(ids))
        diff[np.searchsorted(ids,iy)]+=vb
        diff[np.searchsorted(ids,ix)]-=va
        vals.append(float(np.abs(weights[n][ids]*diff).sum()))
    scores.append((fam,max(vals),i,[int(j),int(k)]))
selected=[max((s for s in scores if s[0]==f),key=lambda s:s[1]) for f in ('core','wing','same')]
print(json.dumps(dict(state=history['state'],indices=[s[2] for s in selected],selected=selected,excluded=sorted(exclude),inputs={str(p.relative_to(root)):hashlib.sha256(p.read_bytes()).hexdigest() for p in inputs}),indent=2))
