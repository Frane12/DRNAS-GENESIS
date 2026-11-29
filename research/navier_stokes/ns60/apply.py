#!/usr/bin/env python3
"""Apply the opt-in NS60 overlay to the pinned 0.41.1 runtime.
Keep a clean checkout/backup. Never bypass the installation verifier.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

BASE = '20594ecb145fb5af2201482b9eb1c1c54083614a'
G = 'core/physics/genesis_bundle/DRNAS_GENESIS_0_13/nhc_schema.py'
F = 'core/integration/ns_fourier.py'
R = 'core/integration/ns_reconstruction.py'
B = 'developer_kit/bridge.py'
S = 'developer_kit/proposal.schema.json'
NEW = 'core/integration/ns60.py'
HASHES = {F:'704167b163ec9b16d0e440dd1175f8d8a84b5f63',R:'66e9ddd309136d703399a2055f6a11d50e0c29da',G:'49d938da1561bbae5f32498721a80e3613676bd3',B:'aae237fa5d79db754b4f8390ed0a0967f2a23144',S:'4a7d2671edd75791d5a459ce49bba90c0cbd5aa4'}
PAYLOAD_SHA256 = 'ab548e8112539079d257368511b21fa9b014f9c4df984aa9829aa3be062bf7cc'


def replace_once(s, old, new):
    if s.count(old) != 1:
        raise ValueError('Unexpected source layout: '+old[:100])
    return s.replace(old,new,1)

def patched(sources):
    out = dict(sources)
    out[F] = replace_once(replace_once(out[F], 'order not in (0, 1, 2):', 'order not in (0, 1, 2, 3):'), 'max_order 0, 1 or 2.', 'max_order 0, 1, 2 or 3.')
    old = '    viscosity, max_order, w = ns.parse(task)\n'
    out[R] = replace_once(out[R],old,old+'    if max_order == 3:\n        from .ns60 import search as search60\n        return search60(task, task_sha, check)\n')
    old = '    _, max_order, w = ns.parse(task)\n'
    out[R] = replace_once(out[R],old,old+'    if "majorant" in certificate:\n        from .ns60 import verify as verify60\n        return verify60(task, certificate)\n')
    old = '            require(0<=p[\'ratio_upper_ppm\']<=1_000_000)\n'
    out[G] = replace_once(out[G],old,old+"            if 'majorant' in c:\n                require(t.get('max_order')==3)\n                p.update(majorant=enum(c['majorant'],('vector_abel',)),gamma=rational(c['gamma']),third_variant=enum(c['third_variant'],('none','cc','full')))\n")
    out[B] = replace_once(out[B],"'max_order':2}","'max_order':3}")
    out[S] = replace_once(out[S],'"max_order": {"type": "integer", "minimum": 0, "maximum": 2}', '"max_order": {"type": "integer", "minimum": 0, "maximum": 3}')
    for path, data in out.items():
        if path.endswith('.py'): compile(data,path,'exec')
        else: json.loads(data)
    return out


def git_blob(data):
    return hashlib.sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()


def entry(data):
    return {'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}


def verify_runtime(root):
    result = subprocess.run([sys.executable,str(root/'verify_installation.py')],cwd=root,env={**os.environ,'PYTHONDONTWRITEBYTECODE':'1'},check=True,capture_output=True,text=True)
    print(result.stdout.strip(),flush=True)


def atomic_write(path,data):
    temp = path.with_name(path.name+'.ns60.tmp')
    if temp.exists() or temp.is_symlink(): raise ValueError('Stale temporary file: '+str(temp))
    try:
        with temp.open('xb') as stream: stream.write(data)
        os.replace(temp,path)
    finally:
        if temp.exists(): temp.unlink()


def apply(root, check_only=False):
    root=root.resolve()
    manifest=root/'RELEASE_MANIFEST.json'
    if not manifest.is_file() or manifest.is_symlink(): raise ValueError('Missing release manifest')
    old_manifest=manifest.read_bytes()
    m=json.loads(old_manifest)
    original={}
    for rel,sha in HASHES.items():
        path=root/rel
        if path.is_symlink() or not path.resolve().is_relative_to(root): raise ValueError('Unsafe path '+rel)
        data=path.read_bytes()
        if git_blob(data)!=sha: raise ValueError('Version mismatch: '+rel+'; expected Git blob '+sha)
        original[rel]=data
    target=root/NEW
    if target.exists() or target.is_symlink() or NEW in m['files'] or not target.resolve().is_relative_to(root): raise ValueError('NS60 destination already exists or is unsafe')
    payload=Path(__file__).with_name('ns60.py').read_bytes()
    if hashlib.sha256(payload).hexdigest()!=PAYLOAD_SHA256: raise ValueError('NS60 payload hash mismatch')
    compile(payload,NEW,'exec')
    changes={k:v.encode() for k,v in patched({k:v.decode() for k,v in original.items()}).items()}
    changes[NEW]=payload
    for rel,data in original.items():
        if any(m['files'][rel].get(k)!=v for k,v in entry(data).items()): raise ValueError('Manifest baseline mismatch: '+rel)
    verify_runtime(root)
    if check_only:
        print('CHECK ONLY: pinned baseline verified; no files changed.');return
    for rel,data in changes.items(): m['files'].setdefault(rel,{}).update(entry(data))
    written=[]
    try:
        for rel,data in changes.items():
            atomic_write(root/rel,data);written.append(rel)
        atomic_write(manifest,(json.dumps(m,ensure_ascii=False,indent=2)+'\n').encode())
        verify_runtime(root)
    except BaseException:
        for rel in reversed(written):
            if rel in original: atomic_write(root/rel,original[rel])
            else: (root/rel).unlink(missing_ok=True)
        atomic_write(manifest,old_manifest)
        raise
    print('NS60 overlay installed. Default remains max_order=2; opt in with max_order=3.')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--runtime',type=Path,required=True)
    p.add_argument('--check-only',action='store_true')
    a=p.parse_args();apply(a.runtime,a.check_only)
