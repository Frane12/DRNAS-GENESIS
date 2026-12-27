"""Lossless compact archive of the exact saved Fourier field, using Hermitian symmetry."""
import hashlib,json,argparse
from pathlib import Path
import numpy as np
from evolve_matched import Grid,sha
def bytes_sha(u):
 return hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
def pack(p,out):
 p=Path(p);a=np.load(p);n=int(a['n']);g=Grid(n,1);u=a['u'];h=u[:,:,:,:n//2+1]
 assert bytes_sha(g.full(h))==bytes_sha(u)
 meta=json.loads(p.with_suffix('.json').read_text());assert sha(p)==meta['checkpoint_sha256']
 np.savez_compressed(out,half=h,t=a['t'],nu=a['nu'],n=a['n'],cut=a['cut'],original_sha=sha(p),fourier_sha=bytes_sha(u),meta_json=json.dumps(meta))
 print(json.dumps(dict(path=str(out),bytes=Path(out).stat().st_size,sha256=sha(out),source_sha256=sha(p),fourier_sha256=bytes_sha(u),t=float(a['t']),n=n)))
def restore(p,out):
 a=np.load(p);g=Grid(int(a['n']),1);meta=json.loads(str(a['meta_json']));u=g.full(a['half']);assert bytes_sha(u)==str(a['fourier_sha'])
 np.savez_compressed(out,u=u,t=a['t'],nu=a['nu'],n=a['n'],cut=a['cut'])
 meta['restored_from_archive_sha256']=sha(p);meta['original_checkpoint_sha256']=str(a['original_sha']);meta['checkpoint_sha256']=sha(out)
 Path(out).with_suffix('.json').write_text(json.dumps(meta,indent=2))
 print(json.dumps(dict(path=str(out),sha256=sha(out),original_sha256=str(a['original_sha']),fourier_sha256=bytes_sha(u))))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('mode',choices=['pack','restore']);p.add_argument('source');p.add_argument('output');a=p.parse_args();(pack if a.mode=='pack' else restore)(a.source,a.output)
