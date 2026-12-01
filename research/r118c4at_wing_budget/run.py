from pathlib import Path
import subprocess as sp,os,sys,time,json,hashlib,concurrent.futures
D=Path(__file__).resolve().parent
REC=Path('/home/cosmosapjw/Downloads/htt_r109_original_rec')
OLD=D.parent/'r118c4as_central_reference'
env=os.environ|dict(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
def run(a,log,cap):
    t=time.monotonic()
    with log.open('w') as f:
        try:rc=sp.run(a,env=env,stdout=f,stderr=sp.STDOUT,timeout=cap).returncode
        except sp.TimeoutExpired:rc=124
    out=dict(command=a,exit=rc,wall_seconds=time.monotonic()-t,
             log=str(log),log_sha256=hashlib.sha256(log.read_bytes()).hexdigest())
    print(json.dumps(out),flush=True)
    return out
def go(pool,out,order,angular,legacy=False):
    s=json.loads(pool.read_text())['state']
    args=[sys.executable,str((OLD/'central_compiler.py') if legacy else D/'collapsed_compiler.py'),
         '--lane','breakpoint','--rec',str(REC),'--out',str(out),'--workers','1',
         '--temperature',str(s['T']),'--neutral',str(s['nHI']),'--levels','8','16',
         '--pool',str(pool),'--order',str(order),'--angular-mul',str(angular)]
    if not legacy:args+=['--state',s['name']]
    r=run(args,D/(out.name+'_'+out.parent.name+'.log'),900)
    r.update(state=s['name'],output=str(out),order=order,angular=angular,legacy=legacy)
    return r
def compile_all():
    jobs=[(p,D/'base'/p.stem,7,1,False) for p in sorted((D/'pools').glob('*.json'))]
    jobs += [(D/'EQUIVALENCE_POOL.json',D/'legacy',7,1,True),
             (D/'HOLDOUT_POOL.json',D/'frequency15',15,1,False),
             (D/'HOLDOUT_POOL.json',D/'angular2',15,2,False)]
    with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(lambda v:go(*v),jobs))
    (D/'COMPILE.json').write_text(json.dumps(rows,indent=2)+'\n')
    assert all(v['exit']==0 for v in rows)
def replay():
    def hist(n):
        p=D/'runs'/f'rebase_{n}';p.parent.mkdir(exist_ok=True)
        r=run([sys.executable,str(D/'temporal.py'),'--lane','rebase','--n',str(n),
               '--substeps','2','--solver','rank_one','--out',str(p)],D/f'REBASE_{n}.log',600)
        r['n']=n;return r
    with concurrent.futures.ThreadPoolExecutor(2) as ex:rows=list(ex.map(hist,[8,16]))
    (D/'RUNS.json').write_text(json.dumps(rows,indent=2)+'\n')
    assert all(v['exit']==0 for v in rows)
if __name__=='__main__':
    phase=sys.argv[1]
    if phase=='compile':compile_all()
    elif phase=='replay':replay()
    else:
        scripts={'assemble':'assemble.py','regular':'regular_memory.py','equivalence':'audit.py'}
        a=[sys.executable,str(D/scripts[phase])]
        if phase=='equivalence':a+=['equivalence']
        r=run(a,D/(phase.upper()+'.log'),300)
        (D/(phase.upper()+'_RUN.json')).write_text(json.dumps(r,indent=2)+'\n')
        assert r['exit']==0
