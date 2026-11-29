#!/usr/bin/env python3
"""Verify shipped source/data bytes; does not certify scientific claims."""
from pathlib import Path
import hashlib,json,sys
root=Path(__file__).resolve().parent
base=(root/'RELEASE_MANIFEST.json').read_bytes()
manifest=json.loads(base)
files=manifest['files']
version=(root/'INTEGRATION_VERSION').read_text().strip()
if version!=manifest['version']:
 overlay=json.loads((root/'INTEGRATION_MANIFEST.json').read_bytes())
 if overlay['version']!=version or overlay['base_manifest_sha256']!=hashlib.sha256(base).hexdigest():
  raise SystemExit('Integration manifest does not match the release baseline')
 files={**files,**overlay['files']}
bad=[]
for rel,entry in files.items():
 p=root/rel
 if not p.resolve().is_relative_to(root) or not p.is_file() or p.is_symlink():bad.append(rel);continue
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 if h.hexdigest()!=entry['sha256'] or p.stat().st_size!=entry['bytes']:bad.append(rel)
print(json.dumps({'checked_files':len(files),'mismatches':bad,'note':'Local content integrity only, not proof of authorship or physical truth.'},indent=2))
raise SystemExit(bool(bad))
