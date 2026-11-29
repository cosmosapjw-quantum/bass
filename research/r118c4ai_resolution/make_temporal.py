from pathlib import Path
import hashlib,json
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ah_temporal_sparse'
s=(Y/'temporal.py').read_text();edits=[]
def edit(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b);edits.append(dict(old=a,new=b))
edit('import argparse','import argparse\nfrom scipy.sparse import csc_matrix\nfrom scipy.sparse.linalg import splu')
edit('choices=[4,8]','choices=[4,8,16]')
edit("parser.add_argument('--out',type=Path,required=True);","parser.add_argument('--out',type=Path,required=True);parser.add_argument('--solver',choices=['dense','sparse'],default='dense');")
edit("pgraph=np.load(G/'EVENT_GRAPH.npz')","pgraph=np.load(D/'REFINED.npz' if args.n==16 else G/'EVENT_GRAPH.npz')\n if args.n==16:zs=[np.load(D/v['name']/'EVENT.npz') for v in states]")
edit("sparse=np.load(D/'SPARSE.npz')","sparse=np.load(Y0/'SPARSE.npz')")
edit("G=D.parent/'r118c4ag_nonlocal_closure'","G=D.parent/'r118c4ag_nonlocal_closure';Y0=D.parent/'r118c4ah_temporal_sparse'")
edit("M=A.copy();M[ix]=sumrow;factor=lu_factor(M,check_finite=False)\n      def lin(b,tot):\n       b=b.copy();b[ix]=tot;return lu_solve(factor,b,check_finite=False)","M=A.copy();M[ix]=sumrow;factor=splu(csc_matrix(M)) if args.solver=='sparse' else lu_factor(M,check_finite=False)\n      def lin(b,tot):\n       b=b.copy();b[ix]=tot;return factor.solve(b) if args.solver=='sparse' else lu_solve(factor,b,check_finite=False)")
edit("steps=len(led),status=status,seconds=","steps=len(led),status=status,solver=args.solver,seconds=")
edit("sha(D/'SPARSE.npz')","sha(Y0/'SPARSE.npz')")
edit("positive_sha=sha(G/'EVENT_GRAPH.npz')","positive_sha=sha(D/'REFINED.npz' if args.n==16 else G/'EVENT_GRAPH.npz')")
(D/'temporal.py').write_text(s)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
(D/'ADAPTER.json').write_text(json.dumps(dict(source_sha=sha(Y/'temporal.py'),generated_sha=sha(D/'temporal.py'),edits=edits),indent=2)+'\n')
