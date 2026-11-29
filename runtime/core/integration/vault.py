"""Versioned original member bytes; each materialization is verified and isolated."""
import json,os,stat
from pathlib import Path
from .runtime import VAULT,sha,safe_path

def index():return json.loads((VAULT/'index.json').read_text())
def materialize(name,destination,budget=None):
    data=index();key=data['names'][name];record=data['archives'][key];dest=Path(destination)
    dest.mkdir(parents=True,exist_ok=False)
    for item in record['files']:
        if budget:budget.left()
        p=safe_path(dest,item['path']);blob=VAULT/'blobs'/item['sha256'][:2]/item['sha256']
        if not blob.is_file() or blob.stat().st_size!=item['bytes'] or sha(blob)!=item['sha256']:raise ValueError('archive member integrity failure: '+item['path'])
        p.parent.mkdir(parents=True,exist_ok=True)
        import shutil
        shutil.copyfile(blob,p)
        mode=item.get('mode',0)
        p.chmod(0o755 if mode&0o111 else 0o644)
    return dest
