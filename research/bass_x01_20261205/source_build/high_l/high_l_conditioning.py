import json
import numpy as np
from bianchi.matter import tilted_integrate as ti, tilted_moments as tm, freestream as fs
D=np.longdouble
bg=ti.Background()
mass=.7
def reference(t):
    a=np.array(bg.a(t),dtype=D); v=np.array(bg.v(t),dtype=D); m=D(mass)
    q=fs._Q.astype(D)[:,None]; nh=fs._NHAT.astype(D); dq=fs._DQ.astype(D)[:,None]; w=fs._WANG.astype(D)
    P=q[:,:,None]*nh[None,:,:]/a
    E=np.sqrt(m*m+(P*P).sum(axis=2))
    vd=(P*v).sum(axis=2); gam=1/np.sqrt(1-(v*v).sum())
    ep=gam*(E-vd)
    pp=P+v*((gam*gam/(1+gam))*vd-gam*E)[:,:,None]
    wt=dq*q*q*w[None,:]/np.prod(a)/(1+np.exp(np.minimum(q,700)))/E
    rho=(wt*ep*ep).sum(dtype=D)
    flux=np.array([(wt*ep*pp[:,:,i]).sum(dtype=D) for i in range(3)])
    stress=np.array([[(wt*pp[:,:,i]*pp[:,:,j]).sum(dtype=D) for j in range(3)] for i in range(3)])
    stress-=np.eye(3,dtype=D)*stress.trace()/3
    return [np.atleast_1d(rho),flux,stress]
def pack(a):
 return [float(v) for v in np.ravel(a)]


if __name__ == '__main__':
    hist={}
    for name,b in [('n',None),('p','python')]:
     hist[name] = ti.integrate(bg,mass,.2,10,l_max=4,i_max=1,backend=b)
    def ext(t,b):return [np.asarray(tm.J_moment_tilted(bg.a(t),bg.v(t),mass,l,0,backend=b),dtype=D).reshape(-1) for l in range(3)]
    result={'times':{k:[float(t).hex() for t in h['t']] for k,h in hist.items()},'rows':[]}
    for t,ind in [(0.,0),(.2,-1)]:
     high=reference(t)
     exact={k:ext(h['t'][ind], None if k=='n' else 'python') for k,h in hist.items()}
     d={k:[np.asarray(h['J'][ind][(l,0)],dtype=D).reshape(-1) for l in range(3)] for k,h in hist.items()}
     for l in range(3):
      h=np.ravel(high[l]); idx=np.argmax(np.abs(d['p'][l]-exact['p'][l])) if ind else 0
      En=(d['n'][l][idx]-exact['n'][l][idx])/exact['n'][0][0]
      Ep=(d['p'][l][idx]-exact['p'][l][idx])/exact['p'][0][0]
      result['rows'].append(dict(t=t,l=l,idx=int(idx),abs_ndiff_max=float(np.max(abs(d['n'][l]-d['p'][l]))),n_state=float(d['n'][l][idx]),p_state=float(d['p'][l][idx]),n_ex=float(exact['n'][l][idx]),p_ex=float(exact['p'][l][idx]),high=float(h[idx]),state_n_minus_p=float(d['n'][l][idx]-d['p'][l][idx]),ex_n_minus_p=float(exact['n'][l][idx]-exact['p'][l][idx]),n_ex_minus_high=float(exact['n'][l][idx]-h[idx]),p_ex_minus_high=float(exact['p'][l][idx]-h[idx]),nerr=float(abs(En)),perr=float(abs(Ep)),diagnostic_gap=float(abs(abs(En)-abs(Ep))),common_reference_gap=float(abs(d['n'][l][idx]-d['p'][l][idx])/high[0][0])))
    orig=ti.initial_state
    pyinit=orig(bg,mass,4,1,backend='python')
    ti.initial_state=lambda *args,**kw: pyinit
    common=ti.integrate(bg,mass,.2,10,l_max=4,i_max=1)
    for l in range(3):
     j=common['J'][-1][(l,0)]
     pd=hist['p']['J'][-1][(l,0)]
     result.setdefault('common_ic_state_max',[]).append(float(np.max(np.abs(j-pd))))
    print(json.dumps(result, indent=2))
