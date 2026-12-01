from pathlib import Path
import numpy as np, math, json, hashlib
from scipy.constants import c
D=Path(__file__).resolve().parent
AS=D.parent/'r118c4as_central_reference'
AR=D.parent/'r118c4ar_reference_audit'
A=D.parent/'r118c4am_signed_pairs'
W=D.parent/'r118c4ao_coarse_dual'
def load(p): return json.loads(p.read_text())
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def put(p,v): p.write_text(json.dumps(v,indent=2,allow_nan=False)+'\n')
def oldpath(name,lane): return (W if name=='state1329' else A)/lane/name/'EVENT.npz'
def parent(a,n,i):
    t=a[f'ptr{n}']; sl=slice(t[i],t[i+1])
    return a[f'edges{n}'][sl],a[f'values{n}'][sl],a[f'parentE{n}'][i]
def bp(a,n,k,lane='hi'):
    return a[f'{lane}_{k}_{n}_edges'],a[f'{lane}_{k}_{n}_values'],a[f'{lane}_{k}_{n}_E']
def weight(a,n,name):
    z=np.load(W/f'WEIGHT_{n}.npz');ww=z['W_hold'] if name=='state1329' else z['W'][int(np.flatnonzero(z['state_names']==name)[0])]
    N=len(a[f'x{n}']);out=np.zeros(N*N)
    den=float(a['z0'])*8*np.pi*float(a['nu0'])**2*float(a['dnu'])/c**3*float(a['neutral'])
    out[z['edge_i']*N+z['edge_j']]=ww/den
    return out
def con(v,w): return math.fsum(v[1]*w[v[0]])
def distance(a,b):
    edge=np.union1d(a[0],b[0]);v=np.zeros(len(edge));np.add.at(v,np.searchsorted(edge,a[0]),a[1]);np.add.at(v,np.searchsorted(edge,b[0]),-b[1])
    return {'edge_L1_relative':float(np.sum(abs(v))/max(np.sum(abs(b[1])),1e-300)),
            'energy_row_L1_relative':float(np.sum(abs(a[2]-b[2]))/max(np.sum(abs(b[2])),1e-300))}
def main():
    outdir=D/'rebase';outdir.mkdir(exist_ok=True);lift={};rows=[];budget=[]
    for p in sorted((D/'pools').glob('*.json')):
        pool=load(p);name=pool['state']['name'];a=np.load(oldpath(name,'joint'));co=np.load(oldpath(name,'angular'))
        b=np.load(AR/'angular2'/name/'REFERENCE.npz');s=np.load(AS/'base'/name/'REFERENCE.npz');z=np.load(D/'base'/name/'REFERENCE.npz')
        corrections={}
        for label,data in [('C4AR',b),('C4AS',s),('C4AT',z)]:
            for k,i in enumerate(data['indices']):
                assert int(i) not in corrections
                corrections[int(i)]=(label,data,k)
        assert len(corrections)==8
        assert z['indices'].tolist()==pool['indices']
        assert np.array_equal(a['pairs'][z['indices']],z['pairs'])
        for v in [b,s,z]:
            assert all(np.array_equal(a[key],v[key]) for key in ['nu0','dnu','z0','temperature','neutral'])
        result={}
        for n in [8,16]:
            N=len(a[f'x{n}']);flat=np.zeros(N*N);E=np.zeros(N);w=weight(a,n,name)
            for i in range(len(a['pairs'])):
                if i in corrections:
                    label,data,k=corrections[i];val=bp(data,n,k)
                else: val=parent(a,n,i)
                flat[val[0]]+=val[1];E+=val[2]
            S=flat.reshape(N,N);S=-(S+S.T);np.fill_diagonal(S,-S.sum(1));x=a[f'x{n}']
            rowerr=np.linalg.norm(x@S-E)/max(np.linalg.norm(E),1e-300)
            assert rowerr<2e-9
            assert np.all((-np.triu(S,1))>=0)
            result.update({f'x{n}':x,f'S{n}':S,f'E{n}':E})
            if name!='state1329':lift.update({f'{name}_{n}_L':S,f'{name}_{n}_x':x})
            per=[]
            for i,(label,data,k) in sorted(corrections.items()):
                h=bp(data,n,k);l=bp(data,n,k,'lo');o=parent(a,n,i)
                row=dict(state=name,n=n,parent=i,pair=a['pairs'][i].tolist(),cycle=label,
                         hi=con(h,w),lo=con(l,w),old_joint=con(o,w),
                         old_offset=con(h,w)-con(o,w),embedded=con(h,w)-con(l,w),
                         embedded_operator=distance(h,l),old_operator=distance(h,o))
                if label=='C4AT':
                    row['direct']=float(data[f'hi_{k}_{n}_goal'])
                    row['direct_absolute_sum']=float(data[f'hi_{k}_{n}_goalabs'])
                    row['direct_graph_residual']=abs(row['direct']-row['hi'])/max(row['direct_absolute_sum'],1e-300)
                    assert row['direct_graph_residual']<5e-13
                    row['coarse']=con(parent(co,n,i),w)
                    if name=='state1329' and i==434:
                        fq=np.load(D/'frequency15/REFERENCE.npz');an=np.load(D/'angular2/REFERENCE.npz')
                        row['frequency15']=con(bp(fq,n,0),w);row['angular2']=con(bp(an,n,0),w)
                        row['frequency15_minus_base']=row['frequency15']-row['hi']
                        row['angular2_minus_frequency15']=row['angular2']-row['frequency15']
                        row['frequency_operator']=distance(bp(fq,n,0),h)
                        row['angular_operator']=distance(bp(an,n,0),bp(fq,n,0))
                per.append(row);rows.append(row)
            budget.append(dict(state=name,n=n,tested_parents=8,total_parents=len(a['pairs']),
                covered_indices=sorted(corrections),
                sum_absolute_embedded_goal=float(sum(abs(v['embedded']) for v in per)),
                signed_cumulative_old_offset=float(sum(v['old_offset'] for v in per)),
                sum_absolute_old_offset=float(sum(abs(v['old_offset']) for v in per)),
                new_parent_signed_offset=float(sum(v['old_offset'] for v in per if v['cycle']=='C4AT')),
                energy_row_relative=float(rowerr),
                status='FINITE_ESTIMATE_NOT_TOTAL_BOUND'))
        result.update({k:a[k] for k in ['nu0','dnu','z0','temperature','neutral','pairs']})
        for key in ['mass','m2']:
            v=a[key].copy()
            for i,(_,data,k) in corrections.items():v[i]=data[f'hi_{k}_{key}']
            result[key]=v
        dst=outdir/name;dst.mkdir(exist_ok=True);np.savez_compressed(dst/'EVENT.npz',**result)
    np.savez_compressed(outdir/'LIFTED.npz',**lift)
    put(D/'REFERENCE.json',dict(scope='8 of459 positive parent blocks/source; current2 new wings. Actual prescribed-owner scalar COM trajectory follows. Finite discrepancies are estimates.',
       validation=rows,budget=budget,lift_sha256=sha(outdir/'LIFTED.npz')))
    print(json.dumps(budget,indent=2))
if __name__=='__main__':main()
