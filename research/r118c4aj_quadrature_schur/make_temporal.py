from pathlib import Path
import hashlib,json
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4ai_resolution'
s=(Y/'temporal.py').read_text();edits=[]
def edit(a,b):
 global s
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b);edits.append(dict(old=a,new=b))
edit("choices=['dense','sparse']","choices=['dense','sparse','rank_one']")
edit("pgraph=np.load(D/'REFINED.npz' if args.n==16 else G/'EVENT_GRAPH.npz')\n if args.n==16:zs=[np.load(D/v['name']/'EVENT.npz') for v in states]","pgraph=np.load(D/'LIFTED.npz');zs=[np.load(D/v['name']/'EVENT.npz') for v in states]")
edit("bandpar=0.;status='COMPLETE';min_ref=1e99","bandpar=0.;status='COMPLETE';min_ref=1e99;den_min=1e99;max_initial_parity=0.;factor_s=0.;solve_s=0.")
edit("     else:\n      M=A.copy();M[ix]=sumrow;factor=splu(csc_matrix(M)) if args.solver=='sparse' else lu_factor(M,check_finite=False)\n      def lin(b,tot):\n       b=b.copy();b[ix]=tot;return factor.solve(b) if args.solver=='sparse' else lu_solve(factor,b,check_finite=False)\n      dy=lin(rhs,target)","""     else:
      t_start=time.perf_counter()
      if args.solver=='rank_one':
       factor=lu_factor(A,check_finite=False);unit=np.zeros(N);unit[ix]=1.;z=lu_solve(factor,unit,check_finite=False);den=math.fsum(sumrow*z)
       assert den>0 and np.isfinite(den);den_min=min(den_min,den)
       def lin(b,tot):
        y=lu_solve(factor,b,check_finite=False);return y+z*((tot-math.fsum(sumrow*y))/den)
      else:
       M=A.copy();M[ix]=sumrow;factor=splu(csc_matrix(M)) if args.solver=='sparse' else lu_factor(M,check_finite=False)
       def lin(b,tot):
        b=b.copy();b[ix]=tot;return factor.solve(b) if args.solver=='sparse' else lu_solve(factor,b,check_finite=False)
      factor_s+=time.perf_counter()-t_start
      t_start=time.perf_counter();dy=lin(rhs,target);solve_s+=time.perf_counter()-t_start
      if args.solver=='rank_one' and step in [0,len(ids)//2-1,len(ids)-2]:
       M=A.copy();M[ix]=sumrow;bb=rhs.copy();bb[ix]=target
       max_initial_parity=max(max_initial_parity,rel(dy,solve(M,bb,check_finite=False)))""")
edit('dy+=lin(rr,tot)','t_start=time.perf_counter();dy+=lin(rr,tot);solve_s+=time.perf_counter()-t_start')
edit('banded_dense_max_relative=bandpar,min_scaled_stock','banded_dense_max_relative=bandpar,rank_den_min=den_min if args.solver=="rank_one" else None,rank_initial_parity=max_initial_parity,factor_seconds=factor_s,solve_seconds=solve_s,min_scaled_stock')
edit("positive_sha=sha(D/'REFINED.npz' if args.n==16 else G/'EVENT_GRAPH.npz')","positive_sha=sha(D/'LIFTED.npz')")
edit("scope='C4AH time subdivision with source/exterior held at original interval values; prescribed gas; optional positive path compression'","scope='frequency-only quadrature lift with fixed source/exterior and owner clock; same conservation row solved by dense LU or rank-one correction'")
(D/'temporal.py').write_text(s)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
(D/'ADAPTER.json').write_text(json.dumps(dict(source_sha=sha(Y/'temporal.py'),generated_sha=sha(D/'temporal.py'),edits=edits),indent=2)+'\n')
