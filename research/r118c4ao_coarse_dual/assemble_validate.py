"""Reference is opened only after immutable selection receipt exists."""
from select_pairs import *
from robust import mixed
from scipy.stats import spearmanr
def main():
 j=load(D/'SELECTION.json');assert j['raw_sha']==sha(D/'PILOT_ETA.npz');eta0=np.load(D/'PILOT_ETA.npz');ws={n:dict(np.load(D/f'WEIGHT_{n}.npz')) for n in [8,16]};arr={};rows=[];raw={};outdir=D/'pilot';outdir.mkdir()
 for row in j['rows']:
  name=row['state'];root=D if name=='state1329' else P;co=root/'angular'/name/'EVENT.npz';fine=root/'joint'/name/'EVENT.npz';lo=D/'low'/name/'EVENT.npz';assert sha(co)==row['coarse_sha'] and sha(lo)==row['low_sha']
  a,b,l=map(lambda p:dict(np.load(p)),[co,fine,lo]);ids=row['selected'];N=len(a['pairs']);assert N==459 and len(set(ids))==32
  result={};sd=set(ids)
  for n in [8,16]:
   w=ws[n];W=w['W_hold'] if name=='state1329' else w['W'][int(np.flatnonzero(w['state_names']==name)[0])];e=contract(a,b,n,W,w['edge_i'],w['edge_j']);ep=eta0[f'{name}_{n}_pilot_eta'];S=mixed(a,b,n,ids);x=a[f'x{n}'];E=np.zeros(len(x))
   for i in range(N):E+=(b if i in sd else a)[f'parentE{n}'][i]
   assert np.linalg.norm(x@S-E)/max(np.linalg.norm(E),1e-300)<2e-9 and np.max(S-np.diag(S.diagonal()))<=0
   r=math.fsum(e[i] for i in range(N) if i not in sd);corr=float(spearmanr(abs(ep),abs(e)).statistic);sgn=math.fsum(ep);true=math.fsum(e)
   # local directional indicator only for new source; no new physical history.
   rows.append(dict(state=name,n=n,spearman=corr,full_true=true,predicted_full=sgn,true_remaining=r,residual_fraction=abs(r)/max(abs(true),1e-300),sign_agreement=float(np.mean(np.sign(ep)==np.sign(e))),gross_capture=float(np.sum(abs(e[ids]))/np.sum(abs(e))),fine_cpu_selected=float(np.sum(b['pair_cpu_s'][ids])) if 'pair_cpu_s' in b else None))
   raw[f'{name}_{n}_fine_eta']=e
   result.update({f'x{n}':x,f'S{n}':S,f'E{n}':E})
   if name!='state1329':arr.update({f'{name}_{n}_L':S,f'{name}_{n}_x':x})
   for k in ['pairs','nu0','dnu','z0','temperature','neutral']:result[k]=a[k]
   for k in ['mass','m2']:result[k]=np.where(np.isin(np.arange(N),ids),b[k],a[k])
  (outdir/name).mkdir();np.savez_compressed(outdir/name/'EVENT.npz',**result)
  if name=='state1329':
   cost=dict(low_cpu=float(l['pair_cpu_s'].sum()),coarse_cpu=float(a['pair_cpu_s'].sum()),full_fine_cpu=float(b['pair_cpu_s'].sum()),selected_fine_cpu=float(b['pair_cpu_s'][ids].sum()))
 np.savez_compressed(outdir/'LIFTED.npz',**arr);np.savez_compressed(D/'FINE_CHECK.npz',**raw)
 put(D/'VALIDATION.json',dict(selection_sha=sha(D/'SELECTION.json'),scope='fine graph validation after selection lock; new source state1329 actual kernel and local coarse-dual direction only; existing three states full temporal histories',rows=rows,holdout_cpu=cost,raw_sha=sha(D/'FINE_CHECK.npz'),mixed_sha=sha(outdir/'LIFTED.npz')))
 print(rows,flush=True)
if __name__=='__main__':main()
