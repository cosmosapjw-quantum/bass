"""Commit and push one authorized research stage, preserving exact receipts."""
from pathlib import Path
import subprocess as sp,json,sys,datetime
D=Path(__file__).resolve().parent;P=D.parent.parent
receipt=Path.home()/'r118c4ah_bass_receipts_20261130.jsonl'
stage=sys.argv[1];files=sys.argv[2:]
def git(*args):return sp.check_output(['git','-C',str(P),*args],text=True).strip()
assert not git('diff','--cached','--name-only'),'preexisting staged files'
past=[json.loads(x) for x in receipt.read_text().splitlines()] if receipt.exists() else []
order=[f'{p}{i}' for p in ['R','C'] for i in range(1,11)]
assert stage==order[len(past)],(stage,past[-1] if past else None)
base=git('rev-parse','HEAD');branch=git('branch','--show-current')
(D/'PUSH_RECEIPTS.json').write_text(json.dumps(past,indent=2)+'\n')
names=[str(D.relative_to(P)/f) for f in files]+[str(D.relative_to(P)/'PUSH_RECEIPTS.json')]
for f in names:assert (P/f).is_file(),f
sp.run(['git','-C',str(P),'add','--',*names],check=True)
sp.run(['git','-C',str(P),'commit','-m',f'research(BASS): R118-C4AH {stage}'],check=True)
head=git('rev-parse','HEAD');tree=git('rev-parse','HEAD^{tree}')
p=sp.run(['git','-C',str(P),'push','origin',f'HEAD:refs/heads/{branch}'],capture_output=True,text=True)
if p.returncode:raise RuntimeError(p.stdout+p.stderr)
remote=git('ls-remote','origin',f'refs/heads/{branch}').split()[0];assert head==remote
r=dict(repo='BASS',cycle='R118-C4AH',stage=stage,base=base,head=head,tree=tree,remote=remote,branch=branch,files=names,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),push_stdout=p.stdout,push_stderr=p.stderr)
with receipt.open('a') as f:f.write(json.dumps(r)+'\n')
print(json.dumps(r,indent=2))
