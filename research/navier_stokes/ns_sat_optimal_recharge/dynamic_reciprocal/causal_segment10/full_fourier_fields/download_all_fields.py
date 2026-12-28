#!/usr/bin/env python3
"""Read only pinned original fields; verify and reconstruct full spectra. No evolution."""
from pathlib import Path
import urllib.request, hashlib, io
import numpy as np
BASE="https://raw.githubusercontent.com/Frane12/DRNAS-GENESIS/2526746ae745862c85e7ddce39b85c2991a1d829/research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/"
NEW="https://raw.githubusercontent.com/Frane12/DRNAS-GENESIS/main/research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment10/full_fourier_fields/"
ROWS=[[0.012,64,"results/N64_dt5e-05.npz","43d3713ed0028a602a76c4a70713a7b161b274f1",0],[0.024,96,"segment2/N96_dt5e-05.npz","b1a4c3ff61938e26339158d13ae21d25f8b0a8d9",0],[0.0384,96,"segment3/N96_dt0.0001.npz","fa1e9d5868fe752d427432ca2199c1395175e5e0",0],[0.045,128,"raw_segment4/N128_dt0.00015_snapshot_677.npz","b0dffbdc5c6df5fe1b78c769a24f92ecd1476acd22221994ba2c713c6478577c",3],[0.051525,160,"causal_segment5/archive/N160_t051525.npz","fab917b8eb394d13bbaca24879e9cbebe9debdc8f2dc1308e6f762a7b4f20c42",3],[0.06045,192,"causal_segment6/archive/N192_t06045.npz","a6fc61a7d1b239a4f2f3c30d19fbd1568e9bb05332623936e199c6483f0b7ee5",6]]
OUT=Path("drnas_full_fourier_fields")
OUT.mkdir(exist_ok=True)
def fetch(url):
    with urllib.request.urlopen(url,timeout=120) as r:
        return r.read()
def full(z):
    if 'half' in z:
        h=z['half']; n=int(z['n']); ix=(-np.arange(n))%n
        a=np.concatenate([h,np.conj(h[:,ix][:,:,ix][:,:,:,1:n//2][:,:,:,::-1])],axis=-1)
        if 'fourier_sha' in z:
            assert hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest()==str(z['fourier_sha'])
        return a
    return z['u']
def save_original(raw,name,t,n):
    p=OUT/name; p.write_bytes(raw)
    with np.load(io.BytesIO(raw)) as z:
        assert int(z['n'])==n and abs(float(z['t'])-t)<1e-12
        a=full(z)
        assert a.shape==(3,n,n,n)
        np.save(OUT/(p.stem+"_fourier.npy"),a)
        print(name,a.shape,hashlib.sha256(np.ascontiguousarray(a).view(np.uint8)).hexdigest(),flush=True)
for t,n,file,pin,parts in ROWS:
    raw=b''.join(fetch(BASE+file+".part%02d"%i) for i in range(1,parts+1)) if parts else fetch(BASE+file)
    got=hashlib.sha256(raw).hexdigest() if parts else hashlib.sha1(f"blob {len(raw)}\\0".encode().replace(b"\\0",bytes([0]))+raw).hexdigest()
    assert got==pin,(file,got,pin)
    save_original(raw,Path(file).name,t,n)
for name,n in [("N32_t0_full.npz",32),("CORE_periodic_adverse_full.npz",16)]:
    save_original(fetch(NEW+name),name,0,n)
