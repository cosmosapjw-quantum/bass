import numpy as np, json, sys, collections
def load_band(d):
    B={}
    for line in open(d+'/band.tsv').read().splitlines()[1:]:
        p,l,m,lp,mp,re,im=line.split('\t'); B[(p,int(l),int(m),int(lp),int(mp))]=complex(float(re),float(im))
    return B
def summary(d):
    B=load_band(d)
    lmax=max(k[1] for k in B)
    cl=np.loadtxt(d+'/cl.tsv',skiprows=1); fl=np.loadtxt(d+'/flrw_cl.tsv',skiprows=1)
    out={'dir':d,'lmax':lmax}
    out['cl_TT_over_flrw']={int(r[0]):r[1]/f[1] for r,f in zip(cl,fl) if r[0]>=2}
    out['cl_EE_over_flrw']={int(r[0]):r[4]/f[2] for r,f in zip(cl,fl) if r[0]>=2}
    # m-dependence of the diagonal and l, l+2 couplings, relative to sqrt(C_l C_l')
    for pair in ('TT','EE'):
        c={l:np.mean([B[(pair,l,m,l,m)].real for m in range(-l,l+1)]) for l in range(2,lmax+1)}
        spread={l:max(abs(B[(pair,l,m,l,m)].real-c[l]) for m in range(-l,l+1))/c[l] for l in range(2,lmax+1)}
        off={}
        for l in range(2,lmax+1):
            best=0.0
            for lp in range(2,lmax+1):
                for m in range(-l,l+1):
                    for mp in range(-lp,lp+1):
                        if (l,m)==(lp,mp): continue
                        k=(pair,l,m,lp,mp)
                        if k in B: best=max(best,abs(B[k])/np.sqrt(c[l]*c[lp]))
            off[l]=best
        out[pair+'_diag_m_spread']=spread; out[pair+'_max_offdiag_rel']=off
    # BipoSH L=2 (TT) relative to C_l
    bp=collections.defaultdict(float)
    for line in open(d+'/biposh.tsv').read().splitlines()[1:]:
        p,L,l,lp,M,re,im=line.split('\t')
        if p=='TT' and L=='2':
            bp[(int(l),int(lp))]=max(bp[(int(l),int(lp))],abs(complex(float(re),float(im))))
    out['TT_biposh_L2_max']={f"{k[0]},{k[1]}":v for k,v in sorted(bp.items()) if k[0]>=2 and k[1]>=2}
    mean=np.loadtxt(d+'/mean_alm.tsv',skiprows=1)
    c2=sum(r[2]**2+r[3]**2 for r in mean if r[0]==2)/5
    out['mean_template_C2_TT_muK2']=c2
    out['mean_template_C2_EE_muK2']=sum(r[4]**2+r[5]**2 for r in mean if r[0]==2)/5
    out['run']=open(d+'/run.txt').read().splitlines()[3:]
    return out
res=summary(sys.argv[1])
print(json.dumps({k:v for k,v in res.items() if k!='run'},indent=1))
json.dump(res,open(sys.argv[1]+'/summary.json','w'),indent=1)
