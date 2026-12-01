import json,re,numpy as np,hashlib
from pathlib import Path
D=Path(__file__).parent
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
out={}
a=json.loads((D/'LIVE_LONG_old_canonical.json').read_text());b=json.loads((D/'LIVE_LONG_new_canonical.json').read_text())
p=D/'LIVE_LONG_old_canonical.npz';q=D/'LIVE_LONG_new_canonical.npz';assert sha(p)==a['raw_sha'] and sha(q)==b['raw_sha'] and a['pre_sha']==b['pre_sha']
x=np.load(p);y=np.load(q);n=min(a['accepted'],b['accepted']);assert np.array_equal(x['u'][:n+1],y['u'][:n+1])
out['long_pair']=dict(accepted=[a['accepted'],b['accepted']],status=[a['status'],b['status']],dx=float(max(abs(x['x'][:n+1]-y['x'][:n+1]))),dT=float(max(abs(x['T_K'][:n+1]-y['T_K'][:n+1]))),stock_rel=max(rel(x['dy'][i],y['dy'][i]) for i in range(n+1)),history_rel=rel(x['history'][:n],y['history'][:n]),recoil_delta=float(sum(v['thermal']['recoil']-u['thermal']['recoil'] for u,v in zip(a['rows'][:n],b['rows'][:n]))),max_energy=max(abs(v['thermal']['energy']) for v in a['rows']+b['rows']))
r={}
for p in sorted(D.glob('geom_refine/*.csv')):
 assert p.with_suffix('.exit').read_text().strip()=='0';s=p.with_suffix('.log').read_text();a=np.genfromtxt(p,delimiter=',',names=True)
 r[p.stem]=dict(sky2=json.loads(re.search(r'SKY 2 (.+)',s).group(1)),pi=[float(a[k][-1]) for k in ['pi00','pi11','pi22','pi01','pi02','pi12']],gauss=float(re.search(r'gauss=(\S+)',s).group(1)),coll=float(re.search(r'coll=(\S+)',s).group(1)),wall=float(re.search(r'WALL (.+)',s).group(1)))
out['geometry']=r
out['angular_relative_T2']=abs(r['exp_12_8192']['sky2'][0]/r['exp_20_8192']['sky2'][0]-1)
out['time_relative_T2']=abs(r['exp_20_4096']['sky2'][0]/r['exp_20_8192']['sky2'][0]-1)
out['time_relative_pi']=rel(np.array(r['exp_20_4096']['pi']),np.array(r['exp_20_8192']['pi']))
(D/'C8_NUMERIC.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
