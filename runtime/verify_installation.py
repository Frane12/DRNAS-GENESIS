#!/usr/bin/env python3
"""Verify shipped source/data bytes; does not certify scientific claims."""
from pathlib import Path
import hashlib,json,sys
root=Path(__file__).resolve().parent
manifest=json.loads((root/'RELEASE_MANIFEST.json').read_text())
bad=[]
for rel,entry in manifest['files'].items():
 p=root/rel
 if not p.resolve().is_relative_to(root) or not p.is_file() or p.is_symlink():bad.append(rel);continue
 h=hashlib.sha256()
 with p.open('rb') as f:
  for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
 if h.hexdigest()!=entry['sha256'] or p.stat().st_size!=entry['bytes']:bad.append(rel)
print(json.dumps({'checked_files':len(manifest['files']),'mismatches':bad,'note':'Local content integrity only, not proof of authorship or physical truth.'},indent=2))
raise SystemExit(bool(bad))
