from pathlib import Path
import numpy as np,json
from scipy.linalg import expm
p=Path(__file__).parent
z=np.genfromtxt(p/'EXP_PROBE.csv',delimiter=',',names=True)
x=z[z['tau']==0];w=x['w'];n=len(w);E=np.array([np.stack([x[f'{k}{i}'] for i in range(3)],axis=1) for k in ['e','f']]).transpose(1,2,0)
P=E@E.transpose(0,2,1);L=1.5*np.einsum('nai,ab,nbj->nij',E,np.einsum('n,nab->ab',w,P),E)
def full(y):
 y=y.reshape(-1,3);b=np.array([[y[:,0],y[:,2]],[y[:,2],y[:,1]]]).transpose(2,0,1)
 M=np.einsum('n,nai,nij,nbj->ab',w,E,b,E)
 gain=1.5*np.einsum('nai,ab,nbj->nij',E,M,E)
 out=gain-.5*(L@b+b@L)
 return out[:,[0,1,0],[0,1,1]].ravel()
A=np.column_stack([full(v) for v in np.eye(3*n)])
b=np.array([x[f'b{i}'] for i in range(3)]).T.ravel()
rows=[]
for t in [0.01,1.,10.,100.]:
 ref=(expm(t*A)@b).reshape(n,3);q=z[z['tau']==t];actual=np.array([q[f'b{i}'] for i in range(3)]).T
 er=np.linalg.norm(actual-ref)/np.linalg.norm(ref)
 B=np.array([[actual[:,0],actual[:,2]],[actual[:,2],actual[:,1]]]).transpose(2,0,1)
 ledger=abs(w@(actual[:,0]+actual[:,1])-w@(b.reshape(n,3)[:,0]+b.reshape(n,3)[:,1]))
 rows.append(dict(tau=t,relative=float(er),trace_abs=float(ledger),min_eig=float(np.linalg.eigvalsh(B).min())))
 assert er<2e-12 and ledger<1e-10 and rows[-1]['min_eig']>=0
(p/'EXP_VERIFY.json').write_text(json.dumps(rows,indent=2)+'\n');print(rows)
