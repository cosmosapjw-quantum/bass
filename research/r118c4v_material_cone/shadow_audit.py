"""Verify reconstructability and preserve unique native shadow artifacts before cleanup."""
from pathlib import Path
import tarfile,gzip,hashlib,json
D=Path(__file__).resolve().parent;E=Path.home()/'worktrees/rei-htt-thomson-20261124/research/r118c4n_dg_jvp';F=E.parent/'r118c4f_external_stress';H=Path.home()/'r118c4v_native_shadow'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def h(b):return hashlib.sha256(b).hexdigest()
def main():
 bid=json.loads((E/'BUILD_ID.json').read_text());b=json.loads((D/'BUILD.json').read_text());arc=F/'NATIVE_SHADOW_SOURCE.tar.gz';assert sha(arc)==bid['prior_archive']==b['archive_sha'];expected={}
 with tarfile.open(arc) as t:
  for m in t.getmembers():assert m.isfile();expected[m.name]=h(t.extractfile(m).read())
 for name,x in bid['changes'].items():assert sha(E/x['file'])==x['sha'];expected[name]=x['sha']
 expected['bridge/src/main.rs']=sha(D/'instrumented.rs');assert expected['bridge/src/main.rs']==b['instrumented_sha']
 exe=H/'bridge/target/release/c3x_dg_bridge';assert sha(exe)==b['binary_sha'];raw=exe.read_bytes();z=D/'NATIVE_BINARY.gz';z.write_bytes(gzip.compress(raw,mtime=0));assert h(gzip.decompress(z.read_bytes()))==b['binary_sha']
 actual={str(p.relative_to(H)):sha(p) for p in H.rglob('*') if p.is_file() and 'target' not in p.relative_to(H).parts and p.relative_to(H).parts[0]!='run'}
 extra={k:v for k,v in actual.items() if k not in expected};mismatch={k:[v,actual.get(k)] for k,v in expected.items() if actual.get(k)!=v}
 files={}
 for p in (H/'run').iterdir():
  if not p.is_file():raise ValueError('unexpected run directory')
  orig=E/('base_'+p.name);same=orig.exists() and sha(orig)==sha(p)
  if not same:
   dst=D/('native_'+p.name);dst.write_bytes(p.read_bytes());assert sha(dst)==sha(p)
  files[p.name]=dict(sha256=sha(p),prior_path=str(orig) if same else None,local_file=None if same else dst.name)
 # Any unexpected source changes block whole shadow cleanup; preserve them.
 out=dict(shadow=str(H),archive_sha=sha(arc),source_count=len(expected),extra_source=extra,source_mismatches=mismatch,run_files=files,binary_sha=b['binary_sha'],binary_gzip_sha=sha(z),cleanup_eligible=not extra and not mismatch,scope='source archive overlays and instrumented source reconstruct all non-cache files; executable preserved, run output compared to prior Git sources or stored separately')
 (D/'SHADOW_MANIFEST.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({k:v for k,v in out.items() if k!='run_files'},indent=2))
if __name__=='__main__':main()
