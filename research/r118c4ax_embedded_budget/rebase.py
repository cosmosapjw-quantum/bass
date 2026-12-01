from pathlib import Path
import json,math
import numpy as np
from rank import parent,weight,con,read,W0,A,AU,D
from mathcore import envelope
from calibration import compare
def main():
 O=D/'rebase';O.mkdir(exist_ok=False);lift={};rows=[]
 for p in sorted((D/'pools').glob('*.json')):
  v=read(p);name=v['state']['name'];ids=v['indices'];assert len(ids)==1 and not set(ids)&set(v['excluded'])
  z=np.load(D/('higher' if name=='state0' else 'base')/name/'REFERENCE.npz');assert z['indices'].tolist()==ids
  old=np.load(AU/'rebase'/name/'EVENT.npz');joint=dict(np.load((W0 if name=='state1329' else A)/'joint'/name/'EVENT.npz'))
  assert np.array_equal(z['pairs'],joint['pairs'][ids])
  assert all(np.array_equal(z[k],old[k]) and np.array_equal(z[k],joint[k]) for k in ['nu0','dnu','z0','temperature','neutral'])
  out={k:old[k].copy() for k in old.files}
  for n in [8,16]:
   x=old[f'x{n}'];C=-np.triu(old[f'S{n}'],1);flat=C.ravel();En=old[f'E{n}'].copy();w=weight(joint,n,name,AU/'final_dual');w0=weight(joint,n,name,D.parent/'r118c4av_parent_budget'/'final_dual');local=[];rankrow=next(z for z in read(D/'RANKING.json') if z['state']['name']==name);byid={z['index']:z for z in rankrow['selected']}
   for k,i in enumerate(ids):
    a,b,E=parent(joint,n,i);hi=(z[f'hi_{k}_{n}_edges'],z[f'hi_{k}_{n}_values'],z[f'hi_{k}_{n}_E']);lo=(z[f'lo_{k}_{n}_edges'],z[f'lo_{k}_{n}_values'],z[f'lo_{k}_{n}_E'])
    flat[a]-=b;flat[hi[0]]+=hi[1];En+=hi[2]-E
    pred,gross=envelope(w,b,a,hi[1],hi[0]);emb,embgross=envelope(w,lo[1],lo[0],hi[1],hi[0])
    proxy=byid[i]['mesh'][str(n)]
    local.append(dict(state=name,n=n,parent=i,family=byid[i]['family'],pair=byid[i]['pair'],refreshed_prediction=pred,refreshed_edge_abs=gross,old_prediction=con(hi,w0)-con((a,b,E),w0),embedded=emb,embedded_edge_abs=embgross,proxy=proxy['signed'],proxy_edge_abs=proxy['edge_abs'],**compare(proxy['signed'],pred,emb)))
   smallest=float(flat.min());gross=float(np.max(abs(flat)));assert smallest>=-1e-13*max(gross,1e-300),(name,n,smallest,gross)
   roundoff=float(-flat[flat<0].sum());flat[flat<0]=0.
   S=-(C+C.T);np.fill_diagonal(S,-S.sum(1));er=float(np.linalg.norm(x@S-En)/max(np.linalg.norm(En),1e-300));assert er<2e-9
   out[f'S{n}']=S;out[f'E{n}']=En
   if name!='state1329':lift[f'{name}_{n}_L']=S;lift[f'{name}_{n}_x']=x
   rows+=local
   for r in local:r.update(energy_row_relative=er,roundoff_clamp=roundoff)
  for k in ['mass','m2']:
   for j,i in enumerate(ids):out[k][i]=z[f'hi_{j}_{k}']
  folder=O/name;folder.mkdir();np.savez_compressed(folder/'EVENT.npz',**out)
 np.savez_compressed(O/'LIFTED.npz',**lift)
 (D/'REBASE.json').write_text(json.dumps(rows,indent=2,allow_nan=False)+'\n')
 print(rows,flush=True)
if __name__=='__main__':main()
