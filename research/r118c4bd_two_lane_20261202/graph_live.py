"""BASS-only graph comparison: immutable REC reference implementation and prepared state.
Writes all new results here; no REC/REI source, state or DAG mutation.
"""
import argparse,json,sys,math,time,hashlib
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent; B=D.parents[1]
REC=Path.home()/'Downloads/htt_r109_original_rec'
RD=REC/'research/rec_causal_preparation_20261201'
sys.path[:0]=[str(RD),str(REC/'src')]
import extend,causal_preparation as m,finite_provider as f

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def put(p,j):Path(p).write_text(json.dumps(j,indent=2,allow_nan=False)+'\n')
def bind_graph(p,tag,mesh=16):
    # The live REC line basis is 561 nodes. Do not pretend 281 is that basis.
    assert mesh==16
    g=D/('graphs_'+tag)
    rows=[]
    for i,T in enumerate(p.Ts[:3]):
        st=next(v for v in p.states if v['T']==T)
        path=g/st['name']/'EVENT.npz';q=np.load(path)
        assert np.array_equal(q['x16'],p.x) and float(q['temperature'])==T
        den=float(q['z0'])*8*np.pi*p.nu0**2*float(q['dnu'])/(299792458.**3)*float(q['neutral'])
        a=-q['S16']/den;np.fill_diagonal(a,0.)
        assert np.array_equal(a,a.T) and np.min(a)>=0
        p.K[i]=a;p.Es[i]=q['E16']/den
        rows.append(dict(path=str(path),sha=sha(path),T=float(T),nnz=int(np.count_nonzero(a))))
    return rows

def run(tag,provider,steps,long_prep=False):
    t0=time.monotonic()
    if not long_prep:
        p,src,A,n,x,t,y,geo,pre_sha=extend.prepare('capacity_32_s0.0006_p1',steps,1)
    else:
        rd=Path.home()/'worktrees/rec-c4bd-20261202/research/r118c4bd_two_lane_20261202'
        sys.path.insert(0,str(rd));from clock_probe import bind
        locator=json.loads((rd/'native_0.034/RAW_LOCATOR.json').read_text())
        raw=Path(locator['full_archive']);assert sha(raw)==locator['sha256'];pre_sha=locator['sha256']
        z=np.load(raw);n=1134;p=m.HotProblem(None,True);geo=bind(p,.034,n,steps)
        assert np.array_equal(p.he,z['clock'])
        src=m.classical.source();p.gas=np.c_[z['xref'],z['tref']/3000];p.hist={'gas_T':z['tref'].copy()}
        A=np.zeros((len(p.he)-1,p.nr,314,7));A[:n]=z['history'][:n]
        x=float(z['x'][n]);t=float(z['T_K'][n]/3000);y=z['dy'][n].copy();z.close()

    graph=bind_graph(p,tag)
    if provider=='finite20':
        tab=f.bind(p,20,ret=True);src=p.ctx.model
    xs=[x];ts=[t];ys=[y.copy()];rows=[];failure=None
    for i in range(n+1,len(p.he)):
        l,r=p.he[i-1:i+1];Trl=p.Tr0*np.exp(-l);Trr=p.Tr0*np.exp(-r);dt=r-l
        if provider=='canonical':xp,tp=extend.predictor(p,src,i,x,t)
        else:
            xp=x+src.hydrogen_rhs_ln_a(z=np.expm1(-l),x_HII=x,x_e=x,Tm_K=t*3000)*dt
            tp=(Trr+t*3000-Trl)/3000;p.hist['gas_T'][i]=tp*3000
        v,failure=m.solve_step(p,i,x,t,y,A,'capture',xp,tp)
        if v is None:break
        z=v['z'];x=v['x'];t=v['theta'];y=z['y'];A[i-1]=v['co']
        xs.append(x);ts.append(t);ys.append(y.copy())
        rows.append(dict(i=i,u=float(r),x=x,T_K=t*3000,Tr_K=float(Trr),kinetic=z['kinetic'],return_eV_H=z.get('return_eV_H',0.),thermal=z['thermal'],gas_residual=z['res'],min_stock=z['minimum'],number_ledger=z['number_ledger'],energy_ledger=z['energy_ledger'],calls=v['calls']))
        print(tag,provider,i-n,x,t*3000,flush=True)
    out=D/f'LIVE_{"LONG_" if long_prep else ""}{tag}_{provider}.npz'
    np.savez_compressed(out,u=p.he[n:n+len(rows)+1],x=xs,T_K=3000*np.array(ts),dy=ys,history=A[n:n+len(rows)])
    j=dict(scope='identical prepared gas/central stock/causal history, fixed geometry, 21 vs 24 refined parents; BASS graph swap; REC receiver read-only, no complete physical owner claim',tag=tag,provider=provider,steps=steps,accepted=len(rows),status='COMPLETE' if len(rows)==steps else 'REFUSED',graph=graph,shared_graph_paths=p.graph_paths,pre_sha=pre_sha,rec_source={str(q.relative_to(REC)):sha(q) for q in [RD/'extend.py',RD/'causal_preparation.py',RD/'finite_provider.py',REC/'research/r118c4bc_hot_capture/hot.py',REC/'research/r118c4bc_hot_capture/thermal_math.py']},raw_sha=sha(out),rows=rows,failure=failure,seconds=time.monotonic()-t0)
    put(out.with_suffix('.json'),j);print('DONE',tag,provider,j['status'],len(rows),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('tag',choices=['old','new']);a.add_argument('provider',choices=['canonical','finite20']);a.add_argument('--steps',type=int,default=16);a.add_argument('--long-prep',action='store_true');v=a.parse_args();run(v.tag,v.provider,v.steps,v.long_prep)
