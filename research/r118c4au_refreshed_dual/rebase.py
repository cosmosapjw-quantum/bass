from pathlib import Path
import json,math
import numpy as np
from rank import parent,weight,con,read,W0,A,AT,D
def main():
 O=D/'rebase';O.mkdir(exist_ok=False);lift={};rows=[]
 for p in sorted((D/'pools').glob('*.json')):
  v=read(p);name=v['state']['name'];i=v['indices'][0];assert i not in v['excluded']
  z=np.load(D/'base'/name/'REFERENCE.npz');assert z['indices'].tolist()==[i]
  old=np.load(AT/'rebase'/name/'EVENT.npz');joint=np.load((W0 if name=='state1329' else A)/'joint'/name/'EVENT.npz')
  assert np.array_equal(z['pairs'][0],joint['pairs'][i])
  assert all(np.array_equal(z[k],old[k]) and np.array_equal(z[k],joint[k]) for k in ['nu0','dnu','z0','temperature','neutral'])
  out={k:old[k].copy() for k in old.files}
  for n in [8,16]:
   x=old[f'x{n}'];N=len(x);a,b,E=parent(joint,n,i);hi=(z[f'hi_0_{n}_edges'],z[f'hi_0_{n}_values'],z[f'hi_0_{n}_E']);lo=(z[f'lo_0_{n}_edges'],z[f'lo_0_{n}_values'],z[f'lo_0_{n}_E'])
   # operate on upper positive conductance. Old full graph already includes old parent exactly.
   C=-np.triu(old[f'S{n}'],1);flat=C.ravel();flat[a]-=b;flat[hi[0]]+=hi[1]
   smallest=float(flat.min());gross=float(np.max(abs(flat)));assert smallest>=-1e-13*max(gross,1e-300),(name,n,smallest,gross)
   roundoff=float(-flat[flat<0].sum());flat[flat<0]=0.
   S=-(C+C.T);np.fill_diagonal(S,-S.sum(1));En=old[f'E{n}']-E+hi[2];er=float(np.linalg.norm(x@S-En)/max(np.linalg.norm(En),1e-300));assert er<2e-9
   out[f'S{n}']=S;out[f'E{n}']=En
   if name!='state1329':lift[f'{name}_{n}_L']=S;lift[f'{name}_{n}_x']=x
   w=weight(joint,n,name,D);w0=weight(joint,n,name,W0)
   rows.append(dict(state=name,n=n,parent=i,refreshed_prediction=con(hi,w)-con((a,b,E),w),old_prediction=con(hi,w0)-con((a,b,E),w0),embedded=con(hi,w)-con(lo,w),energy_row_relative=er,roundoff_clamp=roundoff))
  for k in ['mass','m2']:out[k][i]=z[f'hi_0_{k}']
  folder=O/name;folder.mkdir();np.savez_compressed(folder/'EVENT.npz',**out)
 np.savez_compressed(O/'LIFTED.npz',**lift)
 (D/'REBASE.json').write_text(json.dumps(rows,indent=2))
 print(rows,flush=True)
if __name__=='__main__':main()
