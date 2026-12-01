"""Replay-independent evidence audit; raw numerical campaigns are separate commands."""
import hashlib,json,subprocess,sys
from pathlib import Path
import numpy as np
from scipy.special import spherical_jn
D=Path(__file__).resolve().parent; B=D.parents[1]
REC=Path.home()/'Downloads/htt_r109_original_rec'; CACHE=Path.home()/'bass_independent_20261201_sources'
def load(p):return json.loads((D/p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def check_hash(p,h):assert sha(p)==h,(p,sha(p),h)
def git(root,*args):return subprocess.check_output(['git','-C',str(root),*args],text=True).strip()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(a),np.linalg.norm(b),1e-300))
def main():
    base=load('BASELINE.json')
    assert git(B,'rev-parse',base['head']+'^{tree}')==base['tree']
    assert git(B,'diff',base['head'],'--','research/ACTIVE_DAG_PROGRESS.json')==''
    hist=load('HISTORY_INDEX.json')
    tree={q.split('\t',1)[1]:q.split('\t',1)[0].split()[2] for q in git(B,'ls-tree','-r',base['head']).splitlines() if '\t' in q}
    assert len(hist)==168 and all(tree[q['path']]==q['blob'] for q in hist)
    assert git(REC,'rev-parse','HEAD')==base['rec_reference']
    assert git(REC,'diff','--name-only')=='' and git(REC,'diff','--cached','--name-only')==''
    # Check actual local donor/source identity; pre-existing untracked files not touched.
    pre=REC/'research/rec_causal_preparation_20261201/capacity_32_s0.0006_p1'
    prep=np.load(pre/'RESULT.npz'); prepj=json.loads((pre/'RESULT.json').read_text());n=prepj['n']
    check_hash(pre/'RESULT.npz',prepj['raw_sha'])
    c1=load('C1_RESULT.json');check_hash(D/'CLASSICAL.npz',c1['raw_sha'])
    check_hash(B/'research/r118c3e_geometry_tracks/zerofine.csv',c1['track_sha'])
    r=np.load(D/'CLASSICAL.npz')
    assert len(r['k'])==72 and len(c1['full'])==6 and np.all(np.diff(r['u'])>0)
    assert np.all(np.isfinite(r['Cl_fine'])) and np.min(r['Cl_fine'])>=0
    assert np.max(abs(r['Cl_damped']-r['Cl_fine'])/np.maximum(abs(r['Cl_fine']),1e-300))<1e-3
    full_err=max(x['L16_L32_los_relative'] for x in c1['full']);assert full_err<4e-4
    t=load('TCA_SWITCH.json')['rows'];assert len(t)==18
    good=[x for x in t if x['threshold']==.03 and x['order']==1]
    assert len(good)==6 and max(x['los_rel'] for x in good)<.0011
    assert all(x['nfev']<x['ref_nfev'] for x in good)
    c2=load('C2_RESULT.json');check_hash(D/'BIANCHI_FV.npz',c2['raw_sha']);z=np.load(D/'BIANCHI_FV.npz')
    assert len(c2['rows'])==12
    for j in c2['rows']:
        key=j['key'];u=z[key+'_u'];J=z[key+'_J'];m=z[key+'_mom']
        assert J.shape==(len(u),2*j['n']) and m.shape==(len(u),3) and np.all(J>0)
        assert np.all(np.isfinite(J)) and np.all(np.diff(u)>0)
        assert j['max_gauss_drift']<1e-5 and j['max_discrete_energy_res']<1e-12
        assert abs(j['final_pi_over_rho']-m[-1,1]/m[-1,0])<1e-14
        assert np.array_equal(np.array(j['Cl']),z[key+'_Cl'])
    ref=[q['exact_collisionless_max_L2'] for q in c2['rows'][:6]]
    assert ref[0]>ref[1]>ref[2] and ref[3]>ref[4]>ref[5]
    assert abs(c2['rows'][5]['qss_pi_per_Sigma']+64/45)<2e-4
    assert max(q['dense_max_abs'] for q in c2['pol_collision'])<1e-11
    track=c2['actual_track'];check_hash(B/'research/r118c3e_geometry_tracks/plusfine.csv',track['source_sha'])
    assert track['map_convention_comparison']['inverse']<1e-8
    lie=load('LIE_RESULT.json')['rows'];assert len(lie)==12
    assert max(q['max_BASS_ray_rhs_error'] for q in lie)<1e-13
    assert max(q['jacobian_relative'] for q in lie)<1e-8
    assert max(q['energy_relative'] for q in lie)<1e-7
    assert all(q['min_pressure_eig']>0 and abs(q['sphere_area']-1)<1e-8 for q in lie)
    sc=load('SKY_COVARIANCE.json');assert sc['source_sha']==c2['raw_sha'];check_hash(D/'SKY_COVARIANCE.npz',sc['raw_sha']);zz=np.load(D/'SKY_COVARIANCE.npz')
    for k,v in sc['rows'].items():
        C=zz[k+'_C'];lm=zz[k+'_lm'];off=C-np.diag(np.diag(C))
        assert np.max(abs(C-C.conj().T))<1e-12 and np.linalg.eigvalsh(C).min()>-1e-12
        assert abs(np.linalg.norm(off)/np.linalg.norm(C)-v['offdiag_relative'])<1e-14 and v['grid_relative']<1e-7
        if k.startswith('FLRW'):
            expected=4*np.pi*spherical_jn(lm[:,0],6.)**2
            assert np.linalg.norm(C-np.diag(expected))/np.linalg.norm(expected)<1e-10
        else:assert v['offdiag_relative']>.1
    graph_records={}; arrays={}
    for prov in ['canonical','finite20']:
        for tag in ['BB','BC']:
            k=f'{tag}_{prov}';j=load('LIVE_'+k+'.json');check_hash(D/f'LIVE_{k}.npz',j['raw_sha'])
            assert j['pre_sha']==prepj['raw_sha']
            for graph in j['graph']:check_hash(graph['path'],graph['sha'])
            for p,h in j['shared_graph_paths'].items():check_hash(p,h)
            for p,h in j['rec_source'].items():check_hash(REC/p,h)
            a=np.load(D/f'LIVE_{k}.npz');l=j['accepted']
            assert l==len(j['rows']) and len(a['u'])==l+1 and a['dy'].shape==(l+1,561)
            assert np.array_equal(a['dy'][0],prep['dy'][n]) and a['x'][0]==prep['x'][n] and abs(a['T_K'][0]-prep['T_K'][n])<1e-12
            assert np.all(np.diff(a['u'])>0) and all(np.all(np.isfinite(a[q])) for q in a.files)
            assert all(q['min_stock']>0 for q in j['rows'])
            assert max(abs(q['thermal']['energy']) for q in j['rows'])<1e-12
            assert max(abs(q['gas_residual']) for q in j['rows'])<1e-12
            assert max(abs(q['energy_ledger']) for q in j['rows'])<1e-8
            assert max(abs(q['number_ledger']) for q in j['rows'])<1e-8
            assert np.array_equal(a['x'][1:],np.array([q['x'] for q in j['rows']]))
            if prov=='canonical':
                assert j['status']=='REFUSED' and l==13
                adm=j['failure']['admissible'];assert adm['reason']=='NO_BRACKET_IN_SAMPLED_ADMISSIBLE_DOMAIN'
                assert all(q['Rtheta']<0 for q in adm['samples'])
            else:assert j['status']=='COMPLETE' and l==16
            graph_records[k]=j;arrays[k]=a
    comparisons={}
    for prov in ['canonical','finite20']:
        k1,k2='BB_'+prov,'BC_'+prov;a,b=arrays[k1],arrays[k2];ja,jb=graph_records[k1],graph_records[k2]
        assert np.array_equal(a['u'],b['u'])
        assert np.array_equal(a['dy'][0],b['dy'][0])
        p=dict(accepted=[ja['accepted'],jb['accepted']],status=[ja['status'],jb['status']],
            max_dx=float(np.max(abs(a['x']-b['x']))),max_dT_K=float(np.max(abs(a['T_K']-b['T_K']))),
            dy_rel=rel(a['dy'],b['dy']),history_rel=rel(a['history'],b['history']),
            recoil_eV_H=[float(sum(v['thermal']['recoil'] for v in j['rows'])) for j in [ja,jb]],
            max_thermal_energy_res=max(abs(q['thermal']['energy']) for j in [ja,jb] for q in j['rows']),
            max_number_ledger=max(abs(q['number_ledger']) for j in [ja,jb] for q in j['rows']),
            max_energy_ledger=max(abs(q['energy_ledger']) for j in [ja,jb] for q in j['rows']))
        p['recoil_abs_delta']=abs(p['recoil_eV_H'][0]-p['recoil_eV_H'][1])
        if prov=='canonical':
            p['upper_boundary_K']=ja['failure']['admissible']['domain_K'][1]
            p['upper_Rtheta']=[j['failure']['admissible']['samples'][0]['Rtheta'] for j in [ja,jb]]
            assert ja['failure']['admissible']['domain_K']==jb['failure']['admissible']['domain_K']
        comparisons[prov]=p
    upstream=load('UPSTREAM.json');sources=[j for j in upstream if j['status']=='SOURCE_READ'];assert len(sources)==7 and len(upstream)==9
    count=0
    for j in sources:
        for f in j['files']:
            check_hash(CACHE/j['name']/f['path'],f['sha']);count+=1
    camb=load('CAMB_RESULT.json');assert camb['version']=='2.0.5'
    arr=np.load(D/'CAMB_TT.npz');assert np.all(np.isfinite(arr[arr.files[0]]))
    # Persist scoped evidence summary, not an original DAG admission.
    c3=dict(scope='same causal preparation and receiver, paired BB/BC graph sensitivity; no continuum accuracy bound or full physical-owner validation',comparisons=comparisons,
        total_accepted=sum(j['accepted'] for j in graph_records.values()),source_commit_REC=base['rec_reference'])
    (D/'C3_RESULT.json').write_text(json.dumps(c3,indent=2,allow_nan=False)+'\n')
    out=dict(status='SCOPED_ARTIFACT_AND_INVARIANT_CHECKS_PASS',history_blobs=len(hist),upstream_repositories=len(sources),upstream_files=count,
        C1=dict(TLA_modes=len(r['k']),full_k=len(c1['full']),hybrid_lanes=len(t),max_L16_L32_los_rel=full_err,max_TCA03_los_rel=max(x['los_rel'] for x in good),TCA03_RHS_ratio_range=[min(x['nfev']/x['ref_nfev'] for x in good),max(x['nfev']/x['ref_nfev'] for x in good)]),
        C2=dict(runs=len(c2['rows']),lie_representatives=len(lie),max_gauss_drift=max(q['max_gauss_drift'] for q in c2['rows']),max_discrete_energy_res=max(q['max_discrete_energy_res'] for q in c2['rows']),max_lie_jacobian_rel=max(q['jacobian_relative'] for q in lie),max_lie_energy_rel=max(q['energy_relative'] for q in lie),max_pol_dense_abs=max(q['dense_max_abs'] for q in c2['pol_collision']),finite_shear_cov_offdiag=sc['rows']['BI_FINITE_SHEAR']['offdiag_relative']),
        C3=c3,limitations=['artifact checks are not a rerun of every campaign','no full repository regression','original DAG remains PARTIAL_ADVANCE_NOT_ADMITTED','all parent dependencies and source cache required for reproduction'])
    (D/'VERIFICATION.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2,allow_nan=False))
if __name__=='__main__':main()
