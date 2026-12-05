import numpy as np
from bianchi.matter import tilted_integrate as ti
R=np.longdouble
def gauss(n):
    pi=np.arccos(R(-1))
    x=np.cos(pi*(np.arange(n,dtype=R)+R('.75'))/(R(n)+R('.5')))
    for _ in range(10):
        a,b=np.ones_like(x),x.copy()
        for k in range(2,n+1):
            a,b=b,((2*k-1)*x*b-(k-1)*a)/k
        dp=n*(a-x*b)/(1-x*x)
        dx=b/dp; x-=dx
        if max(abs(dx)) < 2*np.finfo(R).eps: break
    a,b=np.ones_like(x),x.copy()
    for k in range(2,n+1): a,b=b,((2*k-1)*x*b-(k-1)*a)/k
    dp=n*(a-x*b)/(1-x*x)
    return x,2/((1-x*x)*dp*dp)
def ref(a,v,nr,na):
    a=np.array(a,dtype=R); v=np.array(v,dtype=R); m=R(.7)
    x,wr=gauss(nr); mu,wu=gauss(na)
    phi=(np.arange(na,dtype=R)+R('.5'))*(2*np.arccos(R(-1))/na)
    tw=np.arange(na,dtype=R)*0+2*np.arccos(R(-1))/na
    st=np.sqrt(1-mu*mu)
    N=np.stack([st[:,None]*np.cos(phi),st[:,None]*np.sin(phi),mu[:,None]*np.ones(na,dtype=R)],axis=-1).reshape(-1,3)
    q=3*(1+x)/(1-x); dq=6*wr/(1-x)**2; f=np.exp(-q)/(1+np.exp(-q))
    w=(q*q*dq*f/np.prod(a))[:,None]*np.outer(wu,tw).ravel()
    p=q[:,None,None]*N[None,:,:]/a
    E=np.sqrt(m*m+(p*p).sum(axis=2))
    gam=1/np.sqrt(1-(v*v).sum()); vp=(p*v).sum(axis=2)
    Ep=gam*(E-vp); pp=p+v*(gam*gam/(1+gam)*vp-gam*E)[:,:,None]
    rho=(w*Ep**2/E).sum(); flux=(w[:,:,None]*Ep[:,:,None]*pp/E[:,:,None]).sum(axis=(0,1))
    stress=np.einsum('ra,rai,raj->ij',w/E,pp,pp)
    stress-=np.eye(3,dtype=R)*(np.trace(stress)/3)
    return [np.ravel(i) for i in (rho,flux,stress)]
bg=ti.Background()
for T in (0.,.2):
    a,v=bg.a(T),bg.v(T)
    if T==.2: t='end'
    else: t='initial'
    wide=ref(a,v,96,24); fine=ref(a,v,128,32)
    print(t,'mantissa',np.finfo(R).nmant,'grid refinement, component max abs',*[float(np.max(abs(i-j))) for i,j in zip(wide,fine)])
    for p in ['rust_required','python']:
        data=[np.ravel(ti.TM.J_moment_tilted(a,v,.7,l,0,backend=p)) for l in range(3)]
        print(t,p,'component max abs vs refined independent stress',*[float(np.max(abs(i-j))) for i,j in zip(data,fine)])
