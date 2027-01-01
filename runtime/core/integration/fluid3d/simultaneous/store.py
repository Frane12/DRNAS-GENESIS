"""Atomic content-addressed artifacts. A partial write is never a completed lane."""
import gzip
import hashlib
import json
import os
from pathlib import Path
import numpy as np


def plain(value):
    if isinstance(value,np.ndarray):
        return value.tolist()
    if isinstance(value,np.generic):
        return value.item()
    raise TypeError(type(value).__name__)


def encode(data):
    return json.dumps(data,sort_keys=True,allow_nan=False,default=plain,
                      ensure_ascii=False,separators=(',',':')).encode()


def digest(data):
    return hashlib.sha256(encode(data)).hexdigest()


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def read(path):
    data = path.read_bytes()
    if path.suffix=='.gz':
        data = gzip.decompress(data)
    return json.loads(data)


def atomic(path,write):
    path.parent.mkdir(parents=True,exist_ok=True)
    tmp = path.with_suffix(path.suffix+'.tmp')
    with tmp.open('wb') as f:
        write(f)
    os.replace(tmp,path)


def save(path,obj):
    data = encode(obj)
    if path.suffix=='.gz':
        data = gzip.compress(data,compresslevel=3,mtime=0)
    atomic(path,lambda f:f.write(data))


def arrays(path,**values):
    atomic(path,lambda f:np.savez(f,**values))
