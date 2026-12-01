"""Matched leading-order tight coupling -> full polarized hierarchy.
Use the same classical.py background and IC. No calibration to full answer.
"""
from pathlib import Path
import json,time,hashlib
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import spherical_jn
import classical as C
D=Path(__file__).resolve().parent
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def moment(u,y,k,order):
    dg,db,dc,v,vc,ph=y
    a,H,G,B,P,op=C.bg(u);R=3*B/(4*G)
    slip=(k*dg/4+H*v)/(op*(1+1/R)) if order else 0.
    vg=v+R/(1+R)*slip;vb=v-slip/(1+R)
    F2=(32/45)*k*v/op if order else 0.
    ps=ph-2*G*F2/k**2
    pp=-H*ps+((4*G/3+B)*v+P*vc)/k
    return a,H,R,op,vg,vb,F2,ps,pp
def rhs(u,y,k,order):
    dg,db,dc,v,vc,ph=y;a,H,R,op,vg,vb,F2,ps,pp=moment(u,y,k,order)
    return np.array([-4*k*vg/3+4*pp,-k*vb+3*pp,-k*vc+3*pp,(-H*R*v+k*(dg/4-F2/2))/(1+R)+k*ps,-H*vc+k*ps,pp])/H
def proj(u,y,k,L,order):
    dg,db,dc,v,vc,ph=y
    a,H,R,op,vg,vb,F2,ps,pp=moment(u,y,k,order)
    q=np.zeros(5+2*(L+1));q[:5]=[db,dc,vb,vc,ph];q[5]=dg;q[6]=4*vg/3;q[7]=F2;q[6+L]=1.25*F2;q[8+L]=.25*F2
    return q
def integrate(k,u,th,order,L=32):
    kappa=np.array([max(k,C.bg(t)[1])/C.bg(t)[5] for t in u])
    j=int(np.argmax(kappa>th))
    assert 0<j<len(u)-1
    # use actual continuous event rather than grid crossing; don't read full result
    from scipy.optimize import brentq
    us=brentq(lambda t:max(k,C.bg(t)[1])/C.bg(t)[5]-th,u[j-1],u[j],xtol=1e-14)
    d,dc,v,vc,ph=C.initialize(k,u[0],0);y0=[d,.75*d,dc,v,vc,ph]
    p=solve_ivp(lambda u,y:rhs(u,y,k,order),(u[0],us),y0,method='BDF',rtol=1e-9,atol=1e-11,dense_output=True);assert p.success,p.message
    q0=proj(us,p.y[:,-1],k,L,order)
    q=solve_ivp(lambda u,y:C.rhs(u,y,k,L),(us,u[-1]),q0,method='BDF',rtol=1e-9,atol=1e-11,t_eval=u[j:]);assert q.success,q.message
    Y=np.column_stack((np.stack([proj(t,p.sol(t),k,L,order) for t in u[:j]],axis=1),q.y))
    a=np.exp(u);G=1.5*C.Hc**2*C.Og/a**2;F=Y[5:6+L];P=Y[6+L:];ph=Y[4]
    data=dict(dg=F[0],vb=Y[2],vg=.75*F[1],ph=ph,ps=ph-2*G*F[2]/k**2,Pi=F[2]+P[0]+P[2])
    return data,dict(switch_z=float(np.exp(-us)-1),switch_u=float(us),nfev=int(p.nfev+q.nfev),tight_nfev=p.nfev,full_nfev=q.nfev)
def main():
    t=time.monotonic();p=np.load(D/'CLASSICAL.npz');u=p['u'];dist=p['dist'];vis=p['visibility'];tau=p['tau'];H=np.array([C.bg(t)[1] for t in u]);ip=int(np.argmax(vis));rows=[]
    def los(z,k,ls):
        pp=np.gradient(z['ph']+z['ps'],u,edge_order=2);s=vis*(z['dg']/4+z['ps']);out=[]
        for l in ls:
            a=k*dist;j=spherical_jn(l,a);jp=spherical_jn(l,a,True);jpp=-2*jp/a-(1-l*(l+1)/a**2)*j
            out.append(np.trapezoid((s*j+vis*z['vb']*jp+vis*z['Pi']/16*(3*jpp+j))/H+np.exp(-tau)*pp*j,u))
        return np.array(out)
    for k in [.005,.015,.035,.07,.14,.20]:
        ref=C.solve(k,32,u,1e-10);ls=np.unique(np.r_[np.arange(2,60,3),np.linspace(max(2,int(k*dist[ip]*.7)),max(3,int(k*dist[ip]*1.05)),48,dtype=int)])
        goal=los(ref,k,ls)
        for th,order in [(.08,0),(.08,1),(.03,1)]:
            z,m=integrate(k,u,th,order);d=los(z,k,ls);err=float(np.linalg.norm(d-goal)/max(np.linalg.norm(goal),1e-300))
            sref=np.array([ref['dg'][ip]/4+ref['ps'][ip],ref['vb'][ip]]);s=np.array([z['dg'][ip]/4+z['ps'][ip],z['vb'][ip]])
            row=dict(k=k,threshold=th,order=order,los_rel=err,rec_source_rel=float(np.linalg.norm(s-sref)/np.linalg.norm(sref)),ref_nfev=ref['nfev'],**m);rows.append(row);print('TCA',row,flush=True)
    (D/'TCA_SWITCH.json').write_text(json.dumps(dict(scope='asymptotic first-order tight coupling before switch and matched full L32 after; source-transfer and LOS finite sampled ell not spectrum validation',rows=rows,seconds=time.monotonic()-t),indent=2)+'\n')
if __name__=='__main__':main()
