"""Read actual native old/new finite-grid probe and use its IC/readout with installed RK4."""
import sys,math,json
from pathlib import Path
import numpy as np
from bianchi.matter import tilted_integrate as ti, tilted_moments as tm

d=Path(sys.argv[1])
out={}
bg=ti.Background()
actual=tm.J_moment_tilted
native=ti.trajectory_error(bg,.7,.2,10,l_max=4,i_max=1)
py=ti.trajectory_error(bg,.7,.2,10,l_max=4,i_max=1,backend='python')
for method in ('old','new'):
    table={}; grid={}
    for row in (d/(method+'.data')).read_text().splitlines():
        words=row.split()
        if words[0]=='g':
            _,n,_,node,weight=words
            grid.setdefault(int(n),[]).append((float(node),float(weight)))
            continue
        t,l,i=map(int,words[:3]);a=np.array(list(map(float,words[3:])))
        table[t,l,i]=a.reshape((3,)*l) if l else float(a[0])
    def patched(a,v,mass,l,i,*args,**kwargs):
        assert mass==.7 and np.array_equal(v,bg.v0)
        if np.array_equal(a,bg.a(0.)): idx=0
        elif np.array_equal(a,bg.a(float.fromhex('0x1.9999999999999p-3'))): idx=1
        else:raise ValueError(a)
        return table[idx,l,i]
    tm.J_moment_tilted=patched
    try:
        results=ti.trajectory_error(bg,.7,.2,10,l_max=4,i_max=1)
    finally:
        tm.J_moment_tilted=actual
    controls={}
    for n,xw in grid.items():
        norm=math.fsum(w for x,w in xw)
        exact=[0. if k%2 else 2/(k+1) for k in range(2*n)]
        error=max(abs(math.fsum(w*x**k for x,w in xw)-val) for k,val in enumerate(exact))
        controls[n]={'constant_error':norm-2,'max_abs_error_monomials_0_to_2n_minus_1':error}
    out[method]={'trajectory':results,'abs_gap_vs_python':{k:abs(v-py[k]) for k,v in results.items()},
        'original_gate_by_observable':{k:bool(abs(v-py[k])<=1e-12*max(py[k],1e-300)) for k,v in results.items()},'polynomial_control':controls,
        'finite_moment':[float(table[1,0,0]),float(table[1,1,0][2]),float(table[1,2,0][2,2])]}
out['unmodified_native']=native
out['unmodified_python']=py
out['old_matches_installed_native_exactly']=out['old']['trajectory']==native
assert out['old_matches_installed_native_exactly']
print(json.dumps(out,indent=2,allow_nan=False))
