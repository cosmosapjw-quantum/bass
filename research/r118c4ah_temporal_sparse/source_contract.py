"""Verify original forcing integrals under source-owner substeps."""
from pathlib import Path
import numpy as np,json,math,hashlib
D=Path(__file__).resolve().parent;src=D.parent/'r118c4af_positive_source/SOURCE.npz';s=np.load(src);u=s['u'];rows=[]
for q in [1,2,4]:
 clock=np.r_[np.concatenate([np.linspace(a,b,q+1)[:-1] for a,b in zip(u[:-1],u[1:])]),u[-1]];owners=np.repeat(np.arange(len(u)-1),q);dt=np.diff(clock);original=np.diff(u);fields=[]
 for field in ['emit','sink','outer']:
  a=s[field].reshape(len(original),-1);base=np.array([math.fsum(original*v) for v in a.T]);fine=np.array([math.fsum(dt*v[owners]) for v in a.T]);gross=np.array([math.fsum(abs(original*v)) for v in a.T]);defect=np.max(abs(base-fine)/np.maximum(gross,1e-300));assert defect<1e-14
  fields.append(dict(field=field,components=a.shape[1],max_gross_relative=float(defect)))
 rows.append(dict(q=q,steps=len(dt),clock_endpoints_exact=bool(np.array_equal(clock[::q],u)),fields=fields))
(D/'SOURCE_INTEGRALS.json').write_text(json.dumps({'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'rows':rows},indent=2)+'\n');print(json.dumps(rows,indent=2))
