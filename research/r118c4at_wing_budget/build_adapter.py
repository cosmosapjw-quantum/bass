from pathlib import Path
import hashlib,json,shutil
D=Path(__file__).resolve().parent;P=D.parent/'r118c4as_central_reference'
expected=json.loads((D/'IMPLEMENTATION_BASELINE.json').read_text())
def verified(p):
    old=next(x for x in expected['files'] if x['path']==str(p))
    assert hashlib.sha256(p.read_bytes()).hexdigest()==old['sha256']
    return p.read_text()
s=verified(P/'central_compiler.py')
s=s.replace('args=p.parse_args()', "p.add_argument('--state',required=True);args=p.parse_args()")
s=s.replace('from central_nodes import same_nodes','')
pos=s.index('def makeacc')
s=s[:pos]+'''weights={}
for n,x in grids.items():
 w0=np.load(pathlib.Path(__file__).resolve().parent.parent/'r118c4ao_coarse_dual'/f'WEIGHT_{n}.npz')
 ww=w0['W_hold'] if args.state=='state1329' else w0['W'][int(np.flatnonzero(w0['state_names']==args.state)[0])]
 den=z0*8*np.pi*PCC.nu_abs**2*PCC.dnu/PCC.c**3*PCC.nH
 a=np.zeros((len(x),len(x)));i,j=w0['edge_i'],w0['edge_j'];a[i,j]=a[j,i]=ww/den
 weights[n]=a
'''+s[pos:]
s=s.replace("out={'mass':0.,'m2':0.}","out={'mass':0.,'m2':0.,'goal':{n:0. for n in grids},'goalabs':{n:0. for n in grids}}")
s=s.replace("g=D[ok]*pr[ok]*abs(dx[ok]/dd[ok]);h=", "g=D[ok]*pr[ok]*abs(dx[ok]/dd[ok]);gw=g*weights[n][i[ok],j[ok]];acc['goal'][n]+=math.fsum(gw);acc['goalabs'][n]+=math.fsum(abs(gw));h=")
s=s.replace("out={'mass':acc['mass'],'m2':acc['m2']}","out={'mass':acc['mass'],'m2':acc['m2'],'goal':acc['goal'],'goalabs':acc['goalabs']}")
start=s.index('def job(ij):');end=s.index('jobs=[',start)
job='''def job(ij):
 i,j=ij
 # The same-cell rule has mu-dependent nodes and cannot use this collapse.
 assert i<j and j>=17
 A,B=makeacc(i,j),makeacc(i,j);t0=time.process_time()
 samples=0;reuse=0;dcpu=0.;projection_nodes=0;groups=[]
 keys=('ob','om','of')
 par=EX.LANES['production']|{k:EX.LANES['reference'][k]*args.angular_mul for k in keys}
 mu,w=angular(par);a,b=net.state_intervals[j],net.state_intervals[i]
 x=grids[16];ak=x[(x>=a[0])&(x<=a[1])];bk=x[(x>=b[0])&(x<=b[1])]
 assert len(ak)==len(bk)==17 and np.array_equal(ak[[0,-1]],a) and np.array_equal(bk[[0,-1]],b)
 use=np.arange(len(mu))<par['ob']
 use|=EX._crosses_resonance_mean(tuple(a),tuple(b))|((mu>.995)&EX._touching_intervals(tuple(a),tuple(b)))
 for mask,nodes in [(use,uv_rule(ak,bk,PCC.gamma/PCC.dnu,.08,args.order,2*args.order+1)),(~use,tensor_rule(ak,bk,args.order))]:
  if not np.any(mask):continue
  xt,xs,wh,wl=nodes;area=(a[1]-a[0])*(b[1]-b[0])
  assert np.all(wh>=0) and np.all(wl>=0)
  assert abs(wh.sum()-area)<1e-8*area and abs(wl.sum()-area)<1e-6*area
  nt=PCC.nu_abs+PCC.dnu*xt;ns=PCC.nu_abs+PCC.dnu*xs;mus=mu[mask];ws=w[mask]
  groups.append([len(mus),len(nt)])
  for p in range(0,len(nt),8192):
   sl=slice(p,p+8192);collapsed=np.zeros(len(nt[sl]))
   for k in range(0,len(mus),16):
    m=mus[k:k+16];aw=factor*.75*(1+m*m)*ws[k:k+16]
    t=time.process_time();f=density(nt[None,sl],ns[None,sl],m[:,None]);dcpu+=time.process_time()-t
    collapsed+=np.sum(f*aw[:,None],axis=0)
    samples+=f.size;reuse+=len(m)*int(np.count_nonzero(wl[sl]))
   assert np.all(collapsed>=0) and np.all(np.isfinite(collapsed))
   xx=(nt[sl]-PCC.nu_abs)/PCC.dnu;yy=(ns[sl]-PCC.nu_abs)/PCC.dnu
   add(A,xx,yy,collapsed*wh[sl]);add(B,xx,yy,collapsed*wl[sl])
   projection_nodes+=2*len(collapsed)
 return ij,sparse(A),sparse(B),samples,reuse,time.process_time()-t0,dcpu,projection_nodes,groups
'''
s=s[:start]+job+s[end:]
s=s.replace("len(ids) in (1,3)","len(ids) in (1,2)")
s=s.replace("ij,a,b,nr,nl,cpu,dcpu)","ij,a,b,nr,nl,cpu,dcpu,pn,groups)")
s=s.replace("rows.append([nr,nl,cpu,dcpu])","rows.append([nr,nl,cpu,dcpu,pn]);print('groups',groups,flush=True)")
s=s.replace("out[f'{lane}_{ix}_{n}_edges']=edge", "out[f'{lane}_{ix}_{n}_goal']=v['goal'][n];out[f'{lane}_{ix}_{n}_goalabs']=v['goalabs'][n];out[f'{lane}_{ix}_{n}_edges']=edge")
s=s.replace("density_cpu=sum(r[3] for r in rows),wall=", "density_cpu=sum(r[3] for r in rows),projection_nodes=int(sum(r[4] for r in rows)),state=args.state,grouping='mu-independent wing uv/tensor groups only',wall=")
(D/'collapsed_compiler.py').write_text(s)
for f in ['breakpoint_nodes.py','nested_rule.py','temporal.py']:
    (D/f).write_text(verified(P/f))
p=json.loads((D/'pools/state0.json').read_text());p['indices']=[434];p['pairs']=[[16,27]];p['families']=['wing']
(D/'EQUIVALENCE_POOL.json').write_text(json.dumps(p,indent=2)+'\n')
p=json.loads((D/'pools/state1329.json').read_text());p['indices']=[434];p['pairs']=[[16,27]];p['families']=['wing']
(D/'HOLDOUT_POOL.json').write_text(json.dumps(p,indent=2)+'\n')
print('Adapter written with verified input sources.')
