import numpy as np
from bianchi.matter import tilted_integrate as ti
from unittest.mock import patch
bg=ti.Background()
ref=ti.TM.J_moment_tilted
init=ti.initial_state
def moments(T,back):
    return [np.ravel(ref(bg.a(T),bg.v(T),.7,l,0,backend=back)) for l in range(3)]
def run(tag, back, common_ic=None):
    if common_ic is None:
        h=ti.integrate(bg,.7,.2,10,4,1,backend=back)
    else:
        with patch.object(ti,"initial_state",return_value=common_ic):
            h=ti.integrate(bg,.7,.2,10,4,1,backend=back)
    return h["t"][-1],[np.ravel(h["J"][-1][l,0]) for l in range(3)]
pols=['rust_required','python']
cases={}
for ic in [None,'python']:
    common=init(bg,.7,4,1,backend=ic) if ic else None
    for pol in pols:
        cases[(ic,pol)]=run(ic,pol,common)
T=0.2
rr={b:moments(T,b) for b in pols}
for ic in [None,'python']:
    for terminal in ['separate','python','rust_required']:
        nums=[]
        for b in pols:
            t,x=cases[ic,b]
            reference=rr[b if terminal=='separate' else terminal]
            nums.append(np.array([np.max(abs(ref_i-v))/reference[0][0] for v,ref_i in zip(x,reference)]))
        print("ic",ic,"terminal",terminal,"error",*(str(x.tolist()) for x in nums),"delta_over_old_budget",((nums[0]-nums[1])/(1e-12*nums[1])).tolist())
    for i in range(3):
        print('ic',ic,'l',i,'Time',*[cases[ic,b][0] for b in pols],'endpoint_gap',np.max(abs(cases[ic,pols[0]][1][i]-cases[ic,pols[1]][1][i])),'ref_gap', np.max(abs(rr[pols[0]][i]-rr[pols[1]][i])))
