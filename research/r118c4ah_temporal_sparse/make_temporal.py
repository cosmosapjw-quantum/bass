"""Auditable adapter from pinned C4AG evolution to per-interval substeps."""
from pathlib import Path
import hashlib,json,ast
D=Path(__file__).resolve().parent;src=D.parent/'r118c4ag_nonlocal_closure/evolve_event.py'
assert hashlib.sha256(src.read_bytes()).hexdigest()=='77f05066c70c8ce5d0a2d3e2bcf774c842f49990b6c693fba4fa454b2137e11d'
s=src.read_text();edits=[]
def rep(a,b,count=1):
 global s
 assert s.count(a)==count,(a,s.count(a));s=s.replace(a,b);edits.append(dict(old=a,new=b,count=count))
rep('from scipy.linalg import solve,solve_banded','from scipy.linalg import solve,solve_banded,lu_factor,lu_solve\nimport argparse')
rep("sp=importlib.util.spec_from_file_location('graph',D.parent/'r118c4ad_moving_clock/evolve.py');old=importlib.util.module_from_spec(sp);sp.loader.exec_module(old)","G=D.parent/'r118c4ag_nonlocal_closure'")
rep('def main():',"""def main():
 parser=argparse.ArgumentParser();parser.add_argument('--n',type=int,choices=[4,8],required=True);parser.add_argument('--substeps',type=int,choices=[1,2,4],required=True);parser.add_argument('--epsilon',type=float,default=None);parser.add_argument('--out',type=Path,required=True);args=parser.parse_args();args.out.mkdir(parents=True,exist_ok=True)""")
rep("pgraph=np.load(D/'EVENT_GRAPH.npz')","""pgraph=np.load(G/'EVENT_GRAPH.npz')
 if args.epsilon is not None:
  sparse=np.load(D/'SPARSE.npz');pgraph={tag+'_L':sparse[tag+f'_e{args.epsilon:g}'] for tag in [f"{v['name']}_{args.n}" for v in states]}""")
rep('for n in [1,2,4,8]:','for n in [args.n]:')
rep("cases=[(2,'responsive'),(1,'responsive')]","cases=[(args.substeps,'responsive')]")
rep("   if n==8:cases += [(1,'sourcefree'),(1,'prescribed_net'),(1,'consistent')]\n",'')
rep("ids=np.unique(np.r_[np.arange(0,len(u),stride),len(u)-1]);clock=u[ids];dy=np.zeros(N);", "clock=np.r_[np.concatenate([np.linspace(aa,bb,stride+1)[:-1] for aa,bb in zip(u[:-1],u[1:])]),u[-1]];owners=np.repeat(np.arange(len(u)-1),stride);ids=np.arange(len(clock));assert np.array_equal(clock[::stride],u);dy=np.zeros(N);")
rep("for step,(i,jj) in enumerate(zip(ids[:-1],ids[1:])):","for step,(i,t,t1) in enumerate(zip(owners,clock[:-1],clock[1:])):")
rep("t,t1=u[i],u[jj];dt=t1-t;mid=(t+t1)/2;C,E,pi,gg,pref,ar,rate,d,phase,bluefac=fields(mid,kind);prev=dy.copy();wt=np.diff(u[i:jj+1])/dt","jj=i+1;dt=t1-t;mid=(t+t1)/2;C,E,pi,gg,pref,ar,rate,d,phase,bluefac=fields(mid,kind);prev=dy.copy();wt=np.ones(1)")
rep("M=A.copy();M[ix]=sumrow\n      def lin(b,tot):\n       b=b.copy();b[ix]=tot;return solve(M,b,check_finite=False)","M=A.copy();M[ix]=sumrow;factor=lu_factor(M,check_finite=False)\n      def lin(b,tot):\n       b=b.copy();b[ix]=tot;return lu_solve(factor,b,check_finite=False)")
rep("stride=stride,nodes=N","substeps=stride,epsilon=args.epsilon,nodes=N")
rep("for kind,a0 in arrays.items():np.savez_compressed(D/f'EVOLUTION_{kind}.npz',**a0)","for kind,a0 in arrays.items():np.savez_compressed(args.out/'TRAJECTORY.npz',**a0)")
rep("positive_sha=sha(D/'EVENT_GRAPH.npz')","positive_sha=sha(G/'EVENT_GRAPH.npz'),compressed_sha=sha(D/'SPARSE.npz') if args.epsilon is not None else None,substeps=args.substeps,epsilon=args.epsilon,adapter_sha=sha(Path(__file__))")
rep("(D/'EVOLUTION.json').write_text","(args.out/'RESULT.json').write_text")
rep("source-owned eventwise positive graph on exact C4AF prescribed source/exterior; compare weak/chain at identical clock; no autonomous gas","C4AH time subdivision with source/exterior held at original interval values; prescribed gas; optional positive path compression")
s=s.replace('Positive energy-row chain uses banded solve plus exact summed-row correction.','Positive event graph; one LU factorization reused for residual corrections.')
ast.parse(s);(D/'temporal.py').write_text(s)
(D/'ADAPTER.json').write_text(json.dumps(dict(source=str(src),source_sha256=hashlib.sha256(src.read_bytes()).hexdigest(),output_sha256=hashlib.sha256(s.encode()).hexdigest(),edits=edits),indent=2)+'\n')
print('adapter_valid_ast',len(edits),hashlib.sha256(s.encode()).hexdigest())
