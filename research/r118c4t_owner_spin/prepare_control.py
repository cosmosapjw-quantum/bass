from pathlib import Path
D=Path(__file__).resolve().parent
def ch(s,a,b):
 assert s.count(a)==1,(a,s.count(a));return s.replace(a,b)
s=(D/'native.rs').read_text()
s=ch(s,'let base=read(&a[0]);let plus=','let mut base=read(&a[0]);for (k,row) in base.iter_mut().enumerate(){row[0]=(1./21.)*(0.001*k as f64).exp();row[10]=if k%2==0{0.002}else{0.};}let plus=')
s=ch(s,'else{1e7};','else{1e4};')
(D/'control.rs').write_text(s)
s=(D/'study.py').read_text()
s=ch(s,"D/'native.rs'","D/'control.rs'") if s.count("D/'native.rs'")==1 else s.replace("D/'native.rs'","D/'control.rs'")
s=ch(s,"q,wt,mass,cold=particles(n,w)","q,wt,mass,cold=particles(n,w);base[:,0]=(1/21)*np.exp(.001*np.arange(len(base)));base[:,10]=np.where(np.arange(len(base))%2==0,.002,0.)")
s=ch(s,'neamp=1 if case==0 else 1e7','neamp=1 if case==0 else 1e4')
a=s.index(' pol,pa=polar(Ys,grids,Y[-1:],u);')
s=s[:a]+''' np.savez_compressed(D/'CONTROL.npz',**arr)
 (D/'CONTROL.json').write_text(json.dumps(dict(rows=rows,meta=meta,scope='separate longer-clock controlled table direction; clock stretched to du=.002 and ne amplification 1e4; original physical table history not altered'),indent=2,allow_nan=False)+'\\n')
if __name__=='__main__':main()
'''
s=s.replace("D/'BUILD.log'","D/'CONTROL_BUILD.log'")
(D/'control.py').write_text(s)
