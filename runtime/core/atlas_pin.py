"""Verify the pinned offline ATLAS subset; no Git checkout required."""
import hashlib,json,subprocess
from pathlib import Path
PIN='283af5a80491d31b08250c62e91a8118cc8c20bc'
MANIFEST_SHA='9e23d0af2f48a6fe673dd07d82330cc5b25ee7cf1366f017ec748121b4978f95'
def check_pin(root):
    root=Path(root);p=root/'source_pin.json'
    if p.exists():
        raw=p.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=MANIFEST_SHA:raise ValueError('ATLAS manifest integrity')
        d=json.loads(raw)
        for rel,h in d['files'].items():
            if hashlib.sha256((root/rel).read_bytes()).hexdigest()!=h:raise ValueError('ATLAS source integrity')
        return d['commit']
    return subprocess.check_output(['git','-C',str(root),'rev-parse','HEAD'],text=True).strip()
