"""Seljak 1994 two-fluid limit and a matched scalar intensity/polarization hierarchy.
Flat no-neutrino H+CDM controlled problem; c*eta in Mpc, v=theta/k, phi=1
linear transfer normalization. Prescribed BASS zero-shear electron history.
No external Boltzmann output injected. Not full precision CMB spectra.
"""
import json, time, hashlib, argparse
from pathlib import Path
import numpy as np
from scipy.constants import c, physical_constants
from scipy.interpolate import PchipInterpolator
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.special import spherical_jn
D=Path(__file__).resolve().parent; B=D.parents[1]
MPC=3.085677581491367e22
H0=67.35837*1000/MPC; Hc=H0*MPC/c
Og=2.4728e-5/(.6735837**2); Ob=.02242/.6735837**2; Om=.31242079216478097; Oc=Om-Ob; Ol=1-Om-Og
sig=physical_constants['Thomson cross section'][0]
PATH=B/'research/r118c3e_geometry_tracks/zerofine.csv'
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
track=np.genfromtxt(PATH,names=True,delimiter=','); aa=track['a']; logne=PchipInterpolator(np.log(aa),np.log(track['ne']),extrapolate=False)
def ne(a):
    if a<aa[0]:return track['ne'][0]*(aa[0]/a)**3
    if a>aa[-1]:return track['ne'][-1]*(aa[-1]/a)**3
    return float(np.exp(logne(np.log(a))))
def bg(u):
    a=np.exp(u); g=Og/a**2;b=Ob/a;d=Oc/a
    H=Hc*np.sqrt(g+b+d+Ol*a*a)
    return a,H,1.5*Hc**2*g,1.5*Hc**2*b,1.5*Hc**2*d,a*ne(a)*sig*MPC
def initialize(k,u,L):
    a,H,G,B,C,op=bg(u);v=k*H/(4*G/3+B+C);dg=-(k*k+3*H*H)/(G+.75*(B+C))
    if L==0:return np.array([dg,.75*dg,v,v,1.])
    y=np.zeros(5+2*(L+1));y[:5]=[.75*dg,.75*dg,v,v,1.]
    y[5]=dg;y[6]=4*v/3
    return y

def rhs(u,y,k,L):
    a,H,G,B,C,op=bg(u);R=3*B/(4*G)
    if L==0:
        dg,dc,v,vc,ph=y
        pp=-H*ph+((4*G/3+B)*v+C*vc)/k
        return np.array([-4*k*v/3+4*pp,-k*vc+3*pp,(-H*R*v+k*dg/4)/(1+R)+k*ph,-H*vc+k*ph,pp])/H
    db,dc,vb,vc,ph=y[:5];F=y[5:6+L];P=y[6+L:];vg=.75*F[1];ps=ph-4*G*F[2]/(2*k*k)
    pp=-H*ps+((4*G/3)*vg+B*vb+C*vc)/k
    out=np.zeros_like(y);out[:5]=[-k*vb+3*pp,-k*vc+3*pp,-H*vb+k*ps+op/R*(vg-vb),-H*vc+k*ps,pp]
    f=out[5:6+L];p=out[6+L:]
    f[0]=-k*F[1]+4*pp;f[1]=k/3*(F[0]-2*F[2])+4*k*ps/3+op*(4*vb/3-F[1])
    S=F[2]+P[0]+P[2]
    ll=np.arange(2,L);f[2:L]=k/(2*ll+1)*(ll*F[1:L-1]-(ll+1)*F[3:L+1])-op*F[2:L]
    f[2]+=op*S/10
    # simple zero next multipole; convergence checked against larger L
    f[L]=k*L/(2*L+1)*F[L-1]-op*F[L]
    p[0]=-k*P[1]-op*(P[0]-S/2)
    ll=np.arange(1,L);p[1:L]=k/(2*ll+1)*(ll*P[:L-1]-(ll+1)*P[2:L+1])-op*P[1:L]
    p[2]+=op*S/10;p[L]=k*L/(2*L+1)*P[L-1]-op*P[L]
    return out/H

def solve(k,L,u,rtol=2e-8):
    y0=initialize(k,u[0],L);s=solve_ivp(lambda t,y:rhs(t,y,k,L),(u[0],u[-1]),y0,method='BDF',rtol=rtol,atol=rtol*1e-2,t_eval=u);assert s.success,s.message
    a=np.exp(u);H=np.array([bg(z)[1] for z in u]);G=1.5*Hc**2*Og/a**2;B=1.5*Hc**2*Ob/a;C=1.5*Hc**2*Oc/a
    if L==0:
        dg,dc,v,vc,ph=s.y;db=.75*dg;vb=vg=v;ps=ph;Pi=np.zeros_like(dg)
    else:
        db,dc,vb,vc,ph=s.y[:5];F=s.y[5:6+L];P=s.y[6+L:];dg=F[0];vg=.75*F[1];Pi=F[2]+P[0]+P[2];ps=ph-2*G*F[2]/k**2
    mom=((4*G/3)*vg+B*vb+C*vc)/k
    ham=k*k*ph+3*H*mom+G*dg+B*db+C*dc
    norm=np.abs(k*k*ph)+np.abs(3*H*mom)+np.abs(G*dg)+np.abs(B*db)+np.abs(C*dc)
    return dict(dg=dg,db=db,dc=dc,vb=vb,vg=vg,vc=vc,ph=ph,ps=ps,Pi=Pi,ham_rel=float(np.max(np.abs(ham)/np.maximum(norm,1e-300))),nfev=s.nfev)

def main():
    start=time.monotonic();u0=-np.log(1e6+1);u1=-np.log(501);u=np.linspace(u0,u1,1201)
    # smooth chi integral from same background, today distance includes Lambda
    ud=np.linspace(u0,0,10001);Hd=np.array([bg(t)[1] for t in ud]);ch=cumulative_trapezoid(1/Hd,ud,initial=0);chi=PchipInterpolator(ud,ch)(u);dist=ch[-1]-chi
    H=np.array([bg(t)[1] for t in u]);op=np.array([bg(t)[5] for t in u]);tau=-cumulative_trapezoid((op/H)[::-1],u[::-1],initial=0)[::-1];vis=op*np.exp(-tau);ip=int(np.argmax(vis));a=np.exp(u);R=3*Ob*a/(4*Og)
    # Leading-order photon shear+slip diffusion (polarized), integrated only in tight region.
    diffusion=cumulative_trapezoid((R**2/(1+R)+16/15)/(6*(1+R)*op*H),u,initial=0);kD=1/np.sqrt(diffusion[ip])
    sound=cumulative_trapezoid(1/(H*np.sqrt(3*(1+R))),u,initial=0)
    ks=np.geomspace(.002,.22,72);records=[];tla=[];full=[]
    for k in ks:
        z=solve(k,0,u);records.append(dict(k=float(k),tla_hamiltonian=z['ham_rel'],tla_nfev=z['nfev']));tla.append([z['dg'][ip]/4+z['ps'][ip],z['vb'][ip],z['ph'][ip]])
    # Full hierarchy vs TLA at explicitly selected modes; compare L=16,32 and tolerance.
    for k in [.005,.015,.035,.07,.14,.20]:
        t=solve(k,0,u);f=solve(k,16,u);g=solve(k,32,u,1e-9)
        ls=np.array([2,20,100,200,500,1000,1500,2000])
        def los(z):
            src=vis*(z['dg']/4+z['ps']);pp=np.gradient(z['ph']+z['ps'],u,edge_order=2)
            out=[]
            for l in ls:
                arg=k*dist;j=spherical_jn(l,arg);jp=spherical_jn(l,arg,True);jpp=-2*jp/arg-(1-l*(l+1)/arg**2)*j
                integ=src*j+vis*z['vb']*jp+vis*z['Pi']/16*(3*jpp+j)
                out.append(np.trapezoid(integ/H+np.exp(-tau)*pp*j,u))
            return np.array(out)
        l16=los(f);l32=los(g);lt=los(t)
        full.append(dict(k=k,rec=dict(tla=[float(t['dg'][ip]/4+t['ps'][ip]),float(t['vb'][ip])],L32=[float(g['dg'][ip]/4+g['ps'][ip]),float(g['vb'][ip])]),max_slip=float(np.max(abs(g['vg']-g['vb']))),L16_L32_los_relative=float(np.linalg.norm(l16-l32)/max(np.linalg.norm(l32),1e-300)),tla_L32_los_relative=float(np.linalg.norm(lt-l32)/max(np.linalg.norm(l32),1e-300)),ell=ls.tolist(),tla_los=lt.tolist(),full_los=l32.tolist(),ham=[t['ham_rel'],f['ham_rel'],g['ham_rel']]))
        print('full',k,full[-1]['L16_L32_los_relative'],full[-1]['tla_L32_los_relative'],full[-1]['ham'],flush=True)
    # Thin last scattering, early-ISW omitted. Finite k range and power normalization.
    # Dense k quadrature interpolates TLA source; quadrature refinement is not source-grid convergence.
    src=np.array(tla);ell=np.array([2,10,30,60,100,150,200,250,300,400,500,600,800,1000,1200,1500,1800,2000]);spl=PchipInterpolator(np.log(ks),src,axis=0)
    def cl(n,damped):
        k=np.linspace(ks[0],ks[-1],n);ab=spl(np.log(k));out=[]
        for l in ell:
            x=k*dist[ip];Dlt=ab[:,0]*spherical_jn(l,x)+ab[:,1]*spherical_jn(l,x,True)
            w=np.exp(-2*(k/kD)**2) if damped else 1.
            out.append(4*np.pi*np.trapezoid(w*Dlt**2/k,k))
        return np.array(out)
    raw=cl(8193,False);damp=cl(8193,True);fine=cl(16385,True);err=float(np.max(abs(damp-fine)/np.maximum(abs(fine),1e-300)))
    np.savez_compressed(D/'CLASSICAL.npz',u=u,chi=chi,dist=dist,visibility=vis,tau=tau,k=ks,tla=src,ell=ell,Cl_thin=raw,Cl_damped=damp,Cl_fine=fine)
    out=dict(scope='Seljak two-fluid reduction with matched polarized hierarchy, no neutrinos, prescribed opacity, finite k band and thin-screen diagnostic spectra, not CAMB/CLASS validation',units='c eta in Mpc, rates inverse Mpc, v=theta/k',cosmo=dict(H0_km_s_Mpc=67.35837,Omega_gamma=Og,Omega_b=Ob,Omega_c=Oc,Omega_Lambda=Ol),track_sha=sha(PATH),opacity_extrapolation='ne ~ a^-3 only above z=1600 from same track initial state; no He evolution',z_visibility_peak=float(1/a[ip]-1),sound_Mpc=float(sound[ip]),distance_Mpc=float(dist[ip]),kD_Mpc_inv=float(kD),visibility_integral=float(np.trapezoid(vis/H,u)),max_tla_hamiltonian=max(z['tla_hamiltonian'] for z in records),full=full,ell=ell.tolist(),Dl_thin=(ell*(ell+1)*raw/(2*np.pi)).tolist(),Dl_damped=(ell*(ell+1)*fine/(2*np.pi)).tolist(),cl_quadrature_rel=err,raw_sha=sha(D/'CLASSICAL.npz'),seconds=time.monotonic()-start)
    (D/'C1_RESULT.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print('C1 DONE',out['z_visibility_peak'],out['sound_Mpc'],out['kD_Mpc_inv'],err,flush=True)
if __name__=='__main__':main()
