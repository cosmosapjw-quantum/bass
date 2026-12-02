"""Summarize raw native histories, spin endpoint coefficients and refinement."""
from pathlib import Path
import csv,json,hashlib
import numpy as np
d=Path(__file__).resolve().parent
def read(p):
    with p.open() as f: return list(csv.DictReader(f))
def spin(p): return {r['case']+'_'+r['channel']:[float(r[k]) for k in ('signal','absolute_error','relative_error')] for r in read(p)}
s={}
for row in json.loads((d/'SPIN_RUNS.json').read_text())+json.loads((d/'REFINE_RUNS.json').read_text())+json.loads((d/'TIME_RUNS.json').read_text()):
    assert row['exit']==0
    s[row['tag']]=dict(args=row['args'],entries=spin(d/(row['tag']+'.csv')))
pairs={}
for shells in (0,20):
    pa,pb=[d/f'REC_{t}_{shells}.csv' for t in ('old','new')]
    a,b=read(pa),read(pb)
    assert len(a)==len(b)==1151 and [(r['i'],r['u'],r['mode']) for r in a]==[(r['i'],r['u'],r['mode']) for r in b]
    delta=lambda key:np.array([float(q[key])-float(p[key]) for p,q in zip(a,b)])
    pairs[shells]=dict(steps=len(a)-1,terminal_x=[float(a[-1]['x']),float(b[-1]['x'])],terminal_T_K=[float(a[-1]['T']),float(b[-1]['T'])],max_dx=float(abs(delta('x')).max()),max_dT_K=float(abs(delta('T')).max()),max_dstock=float(abs(delta('stock_sum')).max()),summed_recoil_delta=float(sum(delta('recoil'))),old_sha=hashlib.sha256(pa.read_bytes()).hexdigest(),new_sha=hashlib.sha256(pb.read_bytes()).hexdigest())
out=dict(spin=s,live=pairs,projection=spin(d/'CONTROL_FLRW.csv'),graph=json.loads((d/'PARENT_GRAPH.json').read_text()))
print(json.dumps(out,indent=2,allow_nan=False))
