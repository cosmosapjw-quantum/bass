"""Merge state0 three parent replacements; reproduce complete live input graph."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from scipy.constants import c
ap=argparse.ArgumentParser();ap.add_argument("out",type=Path);ap.add_argument("--reference",type=Path);args=ap.parse_args()
d=Path(__file__).resolve().parent; root=d.parents[1];args.out.mkdir(exist_ok=True,parents=True)
ref=np.load(args.reference or d/'parent_output/REFERENCE.npz')
j=np.load(root/'research/r118c4am_signed_pairs/joint/state0/EVENT.npz')
old=np.load(root/'research/r118c4bd_two_lane_20261202/graphs_new/state0/EVENT.npz')
src=root/'rust/bass_rec_owner/data/rec_autonomous'
res={}
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
for n in (8,16):
    x=old[f'x{n}']; N=len(x)
    upper=-np.triu(old[f'S{n}'],1).copy()
    target=old[f'E{n}'].copy()
    m2=old['m2'].copy()
    embedded=[]
    for row,i in enumerate(ref['indices']):
        lo,hi=j[f'ptr{n}'][i:i+2]
        np.add.at(upper.ravel(),j[f'edges{n}'][lo:hi],-j[f'values{n}'][lo:hi])
        np.add.at(upper.ravel(),ref[f'hi_{row}_{n}_edges'],ref[f'hi_{row}_{n}_values'])
        target+=ref[f'hi_{row}_{n}_E']-j[f'parentE{n}'][i]
        m2[i]=ref[f'hi_{row}_m2']
        dual=np.load(root/f'research/r118c4bc_live_graph/final_dual/WEIGHT_{n}.npz')
        W=np.zeros((N,N))
        den=float(ref['z0'])*8*np.pi*float(ref['nu0'])**2*float(ref['dnu'])/c**3*float(ref['neutral'])
        W[dual['edge_i'],dual['edge_j']]=dual['W'][np.flatnonzero(dual['state_names']=='state0')[0]]/den
        def projected(tag):
            k=f'{tag}_{row}_{n}_'
            out=np.zeros(N*N);out[ref[k+'edges']]=ref[k+'values'];return out
        delta=(projected('hi')-projected('lo'))*W.ravel()
        embedded.append(dict(parent=int(i),signed=delta.sum(),gross=abs(delta).sum()))
    neg=float(-upper[upper<0].sum())
    assert upper.min()>=-1e-13*upper.max();upper=np.maximum(upper,0)
    L=-(upper+upper.T);np.fill_diagonal(L,-L.sum(axis=1))
    E=x@L
    eerr=float(np.linalg.norm(E-target)/np.linalg.norm(target));merr=float(abs(E@x-m2.sum())/m2.sum())
    assert max(eerr,merr)<2e-9
    full=np.fromfile(src/f'graph{n}.bin',dtype='<f8')
    delta=np.fromfile(src/f'bass_delta_{n}_new.bin',dtype='<f8')
    ns,nv=map(int,full[:2]);assert nv==N and np.array_equal(full[2:2+N],x)
    assert list(delta[:3])==[ns,nv,3]
    t=3
    for _ in range(3):
        idx=int(delta[t]);k=int(delta[t+4]);p=2+N+idx*(3+N*N)
        assert np.array_equal(full[p:p+3],delta[t+1:t+4]);t+=5
        ii,jj,vals=delta[t:t+3*k].reshape(-1,3).T;t+=3*k
        graph=full[p+3:p+3+N*N].reshape(N,N)
        ii=ii.astype(int);jj=jj.astype(int);graph[ii,jj]=vals;graph[jj,ii]=vals
    assert t==len(delta)
    hits=[2+N+i*(3+N*N) for i in range(ns) if full[2+N+i*(3+N*N)]==float(ref['temperature'])]
    assert len(hits)==1;p=hits[0]
    g=full[p+3:p+3+N*N].reshape(N,N)
    orig=-old[f'S{n}']/den;np.fill_diagonal(orig,0)
    assert np.array_equal(orig,g)
    prev=args.out/f'old{n}.bin';full.tofile(prev)
    new=-L/den;np.fill_diagonal(new,0)
    changed=int(np.count_nonzero(np.triu(new!=orig,1)));rel=float(abs(new-orig).sum()/orig.sum())
    g[:]=new;out=args.out/f'new{n}.bin';full.tofile(out)
    res[n]=dict(mesh=N,edges_changed=changed,graph_relative_l1=rel,negative_roundoff_mass=neg,energy_relative=eerr,energy_squared_relative=merr,embedded=embedded,old_sha=sha(prev),new_sha=sha(out))
print(json.dumps(res,indent=2))
