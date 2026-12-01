from pathlib import Path
import json,sys,math,hashlib
import numpy as np
from assemble import bp,distance,weight,con,parent,oldpath
D=Path(__file__).resolve().parent;OLD=D.parent/'r118c4as_central_reference'
def load(p):return json.loads(p.read_text())
def put(p,x):p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def equivalence():
    a=np.load(D/'legacy/REFERENCE.npz');b=np.load(D/'base/state0/REFERENCE.npz')
    assert a['indices'].tolist()==[434] and int(b['indices'][0])==434
    assert all(np.array_equal(a[k],b[k]) for k in ['nu0','dnu','z0','temperature','neutral'])
    result=[]
    for lane in ['hi','lo']:
        for n in [8,16]:
            v=distance(bp(a,n,0,lane),bp(b,n,0,lane))
            for key in ['mass','m2']:
                v[key+'_relative']=abs(float(a[f'{lane}_0_{key}'])-float(b[f'{lane}_0_{key}']))/abs(float(a[f'{lane}_0_{key}']))
            assert max(v.values())<5e-13,(lane,n,v)
            result.append(dict(n=n,lane=lane,**v))
    oldwork=a['work'][0];newwork=b['work'][0]
    assert oldwork[0]==newwork[0] and oldwork[1]==newwork[1]
    out=dict(assertion_tested='Same actual state0 parent434, order7 angular1, old full projection vs collapsed; n8 andn16 high/low, identical density sample count',
        rows=result,density_samples=int(oldwork[0]),old_projected_nodes_high_low=int(2*oldwork[0]),
        new_projected_nodes_high_low=int(newwork[4]),
        projection_count_reduction=float(2*oldwork[0]/newwork[4]),
        legacy_worker_cpu_seconds=float(oldwork[2]),collapsed_worker_cpu_seconds=float(newwork[2]),
        legacy_density_cpu_seconds=float(oldwork[3]),collapsed_density_cpu_seconds=float(newwork[3]),
        performance_scope='Same-rule parent CPU observations on shared host; no end-to-end speed certification',
        old_source_sha256=hashlib.sha256((OLD/'central_compiler.py').read_bytes()).hexdigest(),
        new_source_sha256=hashlib.sha256((D/'collapsed_compiler.py').read_bytes()).hexdigest())
    put(D/'EQUIVALENCE.json',out);print(json.dumps(out,indent=2))
def science():
    ref=load(D/'REFERENCE.json');history=[]
    for n in [8,16]:
        cur=load(D/f'runs/rebase_{n}/RESULT.json')['rows'][0]
        prev=load(OLD/f'runs/rebase_{n}/RESULT.json')['rows'][0]
        assert cur['status']=='COMPLETE' and cur['steps']==prev['steps']==3546
        assert max(cur['number_ledger_relative'],cur['energy_ledger_relative'])<1e-5
        assert cur['energy_row_gross_relative']<2e-9
        ds=[v['old_offset'] for v in ref['validation'] if v['cycle']=='C4AT' and v['n']==n and v['state']!='state1329']
        prediction=math.fsum(ds)
        delta=cur['collision_eV_H']-prev['collision_eV_H']
        history.append(dict(n=n,prior=prev['collision_eV_H'],current=cur['collision_eV_H'],
            change=delta,coarse_dual_prediction=prediction,trajectory_response_remainder=delta-prediction,
            steps=cur['steps'],number_ledger_relative=cur['number_ledger_relative'],
            energy_ledger_relative=cur['energy_ledger_relative'],
            energy_row_gross_relative=cur['energy_row_gross_relative'],
            min_scaled_stock=cur['min_scaled_stock'],wall_seconds=cur['seconds']))
    sources=load(D/'IMPLEMENTATION_BASELINE.json')['files']
    current=[dict(path=v['path'],unchanged=hashlib.sha256(Path(v['path']).read_bytes()).hexdigest()==v['sha256']) for v in sources]
    assert all(v['unchanged'] for v in current)
    mem=load(D/'REGULAR_MEMORY.json');eq=load(D/'EQUIVALENCE.json')
    out=dict(scope='8 of459 corrected positive parent blocks/source; prescribed-owner linear-activity scalar COM replay. No self-consistent gas/Bose-nonlinear extension.',
        history=history,budget=ref['budget'],
        new_parent_checks=[v for v in ref['validation'] if v['cycle']=='C4AT'],
        equivalence=eq,independent=dict(matter_memory=mem['matter_memory'],convergence=mem['convergence'],
              high_precision_transition_check=load(D/'HYPERGEOMETRIC_CHECK.json')),
        unchanged_baseline_files=current,
        original_node='R118-C2F-SOURCE-STATE-CALIBRATED-LIVE-RESONANCE-EVOLUTION-01',
        original_status='PARTIAL_ADVANCE_NOT_ADMITTED',original_completion_delta=0)
    put(D/'SCIENCE_AUDIT.json',out);print(json.dumps(history,indent=2))
if __name__=='__main__':{'equivalence':equivalence,'science':science}[sys.argv[1]]()
