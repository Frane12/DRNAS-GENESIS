#!/usr/bin/env python3
"""Recover the exact original mobile DRNAS ZIP from its Git-hosted parts."""
from pathlib import Path
import hashlib, json, zipfile, shutil
import sys
root=Path(__file__).resolve().parent
m=json.loads((root/'manifest.json').read_text())
dest=Path(sys.argv[1]) if len(sys.argv)>1 else root / m['filename']
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
for part in m['parts']:
    p=root/part['path']
    if p.stat().st_size!=part['size_bytes'] or sha(p)!=part['sha256']:
        raise SystemExit('Invalid part: '+str(p))
if dest.exists():
    if dest.stat().st_size==m['size_bytes'] and sha(dest)==m['sha256']:
        print('Already verified:',dest)
        raise SystemExit(0)
    raise SystemExit('Refusing to overwrite: '+str(dest))
dest.parent.mkdir(parents=True,exist_ok=True)
tmp=dest.with_name(dest.name+'.tmp')
with tmp.open('xb') as f:
    for part in m['parts']:
        with (root/part['path']).open('rb') as src: shutil.copyfileobj(src,f)
if tmp.stat().st_size!=m['size_bytes'] or sha(tmp)!=m['sha256']:
    tmp.unlink(); raise SystemExit('Original SHA256 mismatch')
with zipfile.ZipFile(tmp) as z:
    bad=z.testzip()
if bad is not None:
    tmp.unlink(); raise SystemExit('Invalid ZIP entry: '+bad)
tmp.replace(dest)
print('Verified original:',dest)
print('SHA256:',m['sha256'])
