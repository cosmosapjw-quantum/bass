"""Pin and inspect public code sources; external sources are not executed here."""
from pathlib import Path
import json,subprocess,hashlib,urllib.request,re,concurrent.futures
D=Path(__file__).resolve().parent; cache=Path.home()/'bass_independent_20261201_sources'
spec={
'CAMB':('cmbant/CAMB',['fortran/equations.f90','fortran/results.f90','fortran/cmbmain.f90','README.rst','README.md']),
'CLASS':('lesgourg/class_public',['source/perturbations.c','source/transfer.c','source/harmonic.c','tools/evolver_ndf15.c','tools/hyperspherical.c','README.md']),
'AniLoS':('jgvicente/AniLoS',['README.md','anilos/anilos.py','anilos/hierarchy.py','anilos/hybess.pyx','AniLoS/anilos.py','AniLoS/hierarchy.py','AniLoS/hybess.pyx','anilos.py','hierarchy.py','hybess.pyx']),
'AniCLASS':('jgvicente/AniCLASS',['README.md','source/perturbations.c','source/transfer.c','tools/hyperspherical.c']),
'SONG':('coccoinomane/song',['README.md','source/perturbations2.c','source/transfer2.c','source/bispectra.c']),
'BIANCHI':('astro-informatics/bianchi',['README.md','README','README.txt','src/bianchi.f90','src/bianchi_mod.f90']),
'CMBEasy':('cmbeasy/cmbeasy',['README.md','README','anisotropy/perturbation.cc']),
'PyCosmo':('PyCosmo/PyCosmo',['README.md','README.rst']),
'Bolt.jl':('xzackli/Bolt.jl',['README.md','src/Bolt.jl']),
}
pat=re.compile(r'tight.?coupl|line.of.sight|bessel|hyperspher|free.stream|multipole|hierarchy|collision|stiff|ndf15|visibility|anisotrop|integrat|shear|quadrature',re.I)
def inspect(item):
    name,(repo,paths)=item;url='https://github.com/'+repo
    try:
        o=subprocess.run(['git','ls-remote',url+'.git','HEAD'],capture_output=True,text=True,timeout=15,env=__import__('os').environ|{'GIT_TERMINAL_PROMPT':'0'})
        rev=o.stdout.split()[0];assert re.fullmatch('[0-9a-f]{40}',rev)
    except Exception as e:return dict(name=name,repo=url,status='REF_UNAVAILABLE',detail=str(e)[:150],files=[])
    # Repository tree discovery for AniLoS and historical Fortran package.
    if name in ('AniLoS','BIANCHI','Bolt.jl','CMBEasy','PyCosmo'):
        try:
            req=urllib.request.Request(f'https://api.github.com/repos/{repo}/git/trees/{rev}?recursive=1',headers={'User-Agent':'BASS-source-audit'})
            tree=json.load(urllib.request.urlopen(req,timeout=10))['tree']
            discovered=[x['path'] for x in tree if x['type']=='blob' and (re.search(r'(anilos|hierarchy|hybess|perturbation|transfer|bianchi|boltzmann|readme|solver)',x['path'],re.I)) and re.search(r'\.(py|pyx|f90|f|c|cc|jl|md|rst)$',x['path'],re.I)]
            paths=list(dict.fromkeys(paths+discovered[:12]))
        except Exception:pass
    files=[];errors=[]
    for p in paths:
        try:
            u=f'https://raw.githubusercontent.com/{repo}/{rev}/{p}';req=urllib.request.Request(u,headers={'User-Agent':'BASS-source-audit'});b=urllib.request.urlopen(req,timeout=8).read()
            if len(b)>5_000_000:continue
            target=cache/name/p;target.parent.mkdir(parents=True,exist_ok=True);target.write_bytes(b)
            lines=b.decode('utf-8',errors='replace').splitlines();hit=[dict(line=i+1,text=x.strip()[:250]) for i,x in enumerate(lines) if pat.search(x)]
            # deterministic sample across file, not a claim of exhaustive code review
            if len(hit)>22:hit=[hit[i] for i in sorted(set(round(j*(len(hit)-1)/21) for j in range(22)))]
            files.append(dict(path=p,sha=hashlib.sha256(b).hexdigest(),bytes=len(b),line_count=len(lines),algorithm_excerpts=hit))
        except Exception as e:errors.append([p,str(e)[:100]])
    return dict(name=name,repo=url,commit=rev,status='SOURCE_READ' if files else 'NO_SOURCE_FILE_READ',files=files,failed_paths=errors)
def main():
    with concurrent.futures.ThreadPoolExecutor(6) as e:rows=list(e.map(inspect,spec.items()))
    (D/'UPSTREAM.json').write_text(json.dumps(rows,indent=2)+'\n')
    for r in rows:print(r['name'],r['status'],r.get('commit'),[f['path'] for f in r['files']],flush=True)
if __name__=='__main__':main()
