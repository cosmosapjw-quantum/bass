import json,re,numpy as np
from pathlib import Path
D=Path(__file__).parent
def rel(a,b):return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-300))
def read(p):return json.loads(p.read_text())
r={}
for p in sorted(D.glob('geom/*.csv')):
 j=p.stem;log=p.with_suffix('.log').read_text();a=np.genfromtxt(p,delimiter=',',names=True)
 assert p.with_suffix('.exit').read_text().strip()=='0'
 q=json.loads(re.search(r'SKY 2 (.+)',log).group(1));w=re.search(r'WALL (.+)',log)
 r[j]=dict(pi=[float(a[k][-1]) for k in ['pi00','pi11','pi22','pi01','pi02','pi12']],sky2=q,gauss=float(max(abs(a['gauss']))),min_screen=float(min(a['min_screen'])),wall_s=float(w.group(1)) if w else None)
out={'geometry':r,'pairs':{},'rebase':read(D/'REBASE.json')}
for prov in ['canonical','finite20']:
 a=read(D/f'LIVE_old_{prov}.json');b=read(D/f'LIVE_new_{prov}.json');assert a['pre_sha']==b['pre_sha']
 x=np.load(D/f'LIVE_old_{prov}.npz');y=np.load(D/f'LIVE_new_{prov}.npz');n=min(a['accepted'],b['accepted']);assert np.array_equal(x['u'][:n+1],y['u'][:n+1])
 out['pairs'][prov]=dict(accepted=[a['accepted'],b['accepted']],status=[a['status'],b['status']],dx=float(max(abs(x['x'][:n+1]-y['x'][:n+1]))),dT=float(max(abs(x['T_K'][:n+1]-y['T_K'][:n+1]))),stock_relative=max(rel(x['dy'][i],y['dy'][i]) for i in range(n+1)),recoil_delta_eV_H=float(sum(b['rows'][i]['thermal']['recoil']-a['rows'][i]['thermal']['recoil'] for i in range(n))),min_stock=min(v['min_stock'] for v in a['rows']+b['rows']))
(D/'C7_NUMERIC.json').write_text(json.dumps(out,indent=2)+'\n');print(out['pairs'])
