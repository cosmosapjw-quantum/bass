"""Integrate the original KHW event measure with test-function differences.
No independent endpoint deposition. Use actual C4AA source quadrature.
"""
from pathlib import Path
import sys,json,hashlib,subprocess,os
import numpy as np
D=Path(__file__).resolve().parent;Y=D.parent/'r118c4aa_calibrated_source';Z=D.parent/'r118c4ab_chart_coupling';R=Path.home()/'Downloads/htt_r109_original_rec'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 b=json.loads((Y/'SOURCE_BINDING.json').read_text());prior=Y/'compiler.py';assert sha(prior)==b['generated_compiler']
 for f,h in b['sources'].items():assert sha(R/f)==h
 # Keep all physical source functions and exactly the original integration panel rules.
 prefix=prior.read_text().split("names=['thermal'",1)[0]
 prefix=prefix.replace("p.add_argument('--levels'", "p.add_argument('--native-chart',type=P);p.add_argument('--levels'")
 prefix=prefix.replace("assert levels==[1,2,4,8]","assert levels==[1,2,4,8]")
 s=prefix+'''
# Global grid identity: identical shared boundaries.
grids={n:np.unique((net.state_intervals[:,0,None]+np.diff(net.state_intervals,axis=1)*np.arange(n+1)/n).ravel()) for n in levels}
if args.native_chart:
    grids[0]=np.load(args.native_chart)["x"]
def panel_integrate(nt,ns,mu,ww,i,j,aw,acc):
    D=density(nt,ns,mu)*ww*aw.reshape((-1,)+(1,)*(np.ndim(nt)-1)) if False else density(nt,ns,mu)*ww
    shape=D.shape
    D=(D*aw.reshape((len(aw),)+(1,)*(len(shape)-1))).ravel()
    xt=np.broadcast_to((nt-PCC.nu_abs)/PCC.dnu,shape).ravel()
    xs=np.broadcast_to((ns-PCC.nu_abs)/PCC.dnu,shape).ravel()
    dx=xt-xs;acc["mass"]+=float(D.sum());acc["m2"]+=float(np.dot(D,dx*dx))
    for n,x in grids.items():
        a=np.minimum(len(x)-2,np.maximum(0,np.searchsorted(x,xt,side="right")-1));b=np.minimum(len(x)-2,np.maximum(0,np.searchsorted(x,xs,side="right")-1))
        p=(xt-x[a])/(x[a+1]-x[a]);q=(xs-x[b])/(x[b+1]-x[b])
        assert min(p.min(),q.min())>-1e-10 and max(p.max(),q.max())<1+1e-10
        I=[a,a+1,b,b+1];W=[1-p,p,-(1-q),-q]
        # For coincident basis functions form the actual difference before products.
        for k in range(4):
            for l in range(k+1,4):
                same=I[k]==I[l];W[k]=W[k]+np.where(same,W[l],0.);W[l]=np.where(same,0.,W[l])
        L=len(x);S=acc[n][0];E=acc[n][1];M=acc[n][2]
        for k in range(4):
            E+=np.bincount(I[k],weights=D*dx*W[k],minlength=L)
            for l in range(k,4):
                h=np.bincount(I[k]*L+I[l],weights=D*W[k]*W[l],minlength=L*L).reshape(L,L)
                S+=h
                if k!=l:S+=h.T
        for idx,w in [(a,1-p),(a+1,p),(b,1-q),(b+1,q)]:
            M+=np.bincount(idx,weights=D*dx*dx*w,minlength=L)
def job(ij):
    i,j=ij
    acc={"mass":0.,"m2":0.}
    for n,x in grids.items():acc[n]=[np.zeros((len(x),len(x))),np.zeros(len(x)),np.zeros(len(x))]
    if i==j:
        par=SC.PRODUCTION_LANE;mu,w=angular(par);u,wu=SC._u_rule(i,par["nu"],par["nu_pole"]);y,wy=PCC.leggauss(par["ny"]);a,b=net.state_intervals[i]
        half=np.minimum(u-a,b-u)[None,:,None]
        for k in range(0,len(mu),8):
            m=mu[k:k+8,None,None];s=np.sqrt((1-m)/2);ym=np.minimum(par["ymax"],half/s)
            v=s*ym*y[None,None,:];nt=PCC.nu_abs+PCC.dnu*(u[None,:,None]+v);ns=PCC.nu_abs+PCC.dnu*(u[None,:,None]-v)
            ww=2*s*wu[None,:,None]*ym*wy[None,None,:]
            aw=.5*factor*.75*(1+mu[k:k+8]**2)*w[k:k+8]
            panel_integrate(nt,ns,m,ww,i,j,aw,acc)
    else:
        core=j<17;par=PCC.PRODUCTION_LANE if core else EX.LANES["production"];mu,w=angular(par)
        I,J=(i,j) if core else (j,i);a,b=net.state_intervals[I],net.state_intervals[J]
        use=np.arange(len(mu))<par["ob"]
        if not core:use|=EX._crosses_resonance_mean(tuple(a),tuple(b))|((mu>.995)&EX._touching_intervals(tuple(a),tuple(b)))
        for mask,nodes in [(use,uv_nodes(a,b,par,.05 if core else .08)),(~use,tensor_nodes(a,b,par["nf"]))]:
            if not np.any(mask):continue
            nt,ns,ww=nodes;mus=mu[mask];ws=w[mask]
            for k in range(0,len(mus),8):
                m=mus[k:k+8];aw=factor*.75*(1+m*m)*ws[k:k+8]
                panel_integrate(nt[None,:],ns[None,:],m[:,None],ww,I,J,aw,acc)
    # Sparse storage across worker transfer (same matrix sizes, only local pair nonzeros).
    result=dict(pair=ij,mass=acc["mass"],m2=acc["m2"])
    for n in grids:
        S,E,M=acc[n];q=np.flatnonzero(np.any(S!=0,axis=0)|(E!=0)|(M!=0));result[n]=(q,S[np.ix_(q,q)],E[q],M[q])
    return result
jobs=[(i,j) for i in range(17) for j in range(i+1,35) if net.pair_moments[0,i,j]>0]+[(i,i) for i in range(17)]
out={};total={n:[np.zeros((len(x),len(x))),np.zeros(len(x)),np.zeros(len(x))] for n,x in grids.items()};mass=[];m2=[];start=time.monotonic()
with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
    for k,row in enumerate(pool.map(job,jobs)):
        mass.append(row["mass"]);m2.append(row["m2"])
        for n in grids:
            q,S,E,M=row[n];total[n][0][np.ix_(q,q)]+=S;total[n][1][q]+=E;total[n][2][q]+=M
        if (k+1)%50==0:print("pairs",k+1,"seconds",time.monotonic()-start,flush=True)
out.update(pairs=np.array(jobs),mass=np.array(mass),m2=np.array(m2),nu0=PCC.nu_abs,dnu=PCC.dnu,z0=z0,temperature=PCC.T,neutral=PCC.nH)
result=[]
for n,x in grids.items():
    S,E,M=total[n];sym=np.linalg.norm(S-S.T)/np.linalg.norm(S);S=(S+S.T)/2
    raw_row=float(np.max(abs(S.sum(1)))/np.max(abs(S)))
    # algebraic partition of unity; use offdiagonal as authoritative.
    np.fill_diagonal(S,0);np.fill_diagonal(S,-S.sum(1))
    err=float(np.linalg.norm(x@S-E)/np.linalg.norm(E));e2=float(abs(x@S@x-sum(m2))/sum(m2));em=float(abs(M.sum()-2*sum(m2))/(2*sum(m2)));eig=np.linalg.eigvalsh(S)
    assert max(sym,raw_row,err,e2,em)<2e-9 and eig[0]>-1e-12*eig[-1],(n,sym,raw_row,err,e2,em,eig[0])
    out[f"x{n}"]=x;out[f"S{n}"]=S;out[f"E{n}"]=E;out[f"M{n}"]=M
    result.append(dict(n=n,nodes=len(x),symmetry=sym,raw_row=raw_row,energy_row_relative=err,jump2_relative=e2,marginal_jump_relative=em,eigen_min_scaled=float(eig[0]/eig[-1]),positive_offdiagonal=int(np.count_nonzero((S-np.diag(S.diagonal()))>0))))
np.savez_compressed(root/"WEAK.npz",**out)
(root/"WEAK.json").write_text(json.dumps(dict(rows=result,pairs=len(jobs),mass=sum(mass),jump2=sum(m2),seconds=time.monotonic()-start,sha=sha(root/"WEAK.npz")),indent=2)+"\\n")
print(result,flush=True)
'''
 # z0 is defined in original compiler after names; restore it before new block.
 s=s.replace("# Global grid identity:", "z0=np.exp(-PCC.beta*PCC.h*PCC.nu_abs)\n# Global grid identity:")
 gen=D/'weak_compiler.py';gen.write_text(s)
 from scipy.constants import h,e
 sys.path.insert(0,str(R/'src'));from full_bianchi_hyrec.recoil.original_hyrec_native import E21_EV
 a=np.load(R/'research/r118c4ab_owner_decomposition/OWNERS.npz');q=np.load(Z/'native_snapshot/INTEGRATED.npz');nu=np.r_[a['nu'][135:140],E21_EV*e/h,a['nu'][140:145]];x=(nu-float(q['nu0']))/float(q['dnu']);assert np.all(np.diff(x)>0) and x[0]<-21.25 and x[-1]>21.25
 np.savez(D/'NATIVE_CHART.npz',x=x,nu=nu,indices=np.r_[np.arange(137,142),1,np.arange(142,147)])
 states=[(v['name'],Y/v['name']) for v in b['states'][1:]]+[('native_snapshot',Z/'native_snapshot')]
 receipts=[]
 for name,p in states:
  q=np.load(p/'INTEGRATED.npz');cmd=[sys.executable,str(gen),'--rec',str(R),'--out',str(D/name),'--workers','3','--temperature',str(float(q['temperature'])),'--neutral',str(float(q['neutral']))]
  if name=='native_snapshot':cmd+=['--native-chart',str(D/'NATIVE_CHART.npz')]
  with (D/(name+'.log')).open('w') as f:r=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT,env=os.environ|{'OPENBLAS_NUM_THREADS':'1','OMP_NUM_THREADS':'1'},timeout=420)
  assert r.returncode==0,(name,r.returncode)
  a=np.load(D/name/'WEAK.npz');d=json.loads((D/name/'WEAK.json').read_text());assert sha(D/name/'WEAK.npz')==d['sha']
  # Compare unordered event mass for each actual pair to prior positive Q.
  ix={tuple(v):i for i,v in enumerate(q['pairs'])}
  orig=np.array([q['Q8'][ix[tuple(v)]].sum()*(.5 if v[0]==v[1] else 1.) for v in a['pairs']])
  error=float(np.max(abs(orig-a['mass'])/np.maximum(orig,1e-300)))
  assert error<1e-8,error
  receipts.append(dict(name=name,prior_sha=sha(p/'INTEGRATED.npz'),mass_parity=error,compile=d,command=cmd));print(name,error,d['seconds'],flush=True)
 (D/'COMPILE.json').write_text(json.dumps(dict(compiler_sha=sha(gen),source_compiler_sha=sha(prior),binding_sha=sha(Y/'SOURCE_BINDING.json'),rows=receipts,scope='exact same source quadrature; independent weak event stiffness and moment row; half same-cell weighting'),indent=2)+'\n')
if __name__=='__main__':main()
