#!/usr/bin/env python3
"""Expand a compact archive checkpoint to full normalized complex Fourier u, without changing modes."""
import argparse,shutil,tempfile
from pathlib import Path
import numpy as np
from compact_evolve import Compact,LAYOUT,sha,NU
p=argparse.ArgumentParser();p.add_argument("source");p.add_argument("--out",required=True);p.add_argument("--work",required=True);p.add_argument("--sha");a=p.parse_args()
source=Path(a.source);out=Path(a.out);work=Path(a.work);work.mkdir(parents=True,exist_ok=True)
if a.sha:assert sha(source)==a.sha
with np.load(source) as s:
 assert str(s["layout"].item())==LAYOUT
 n=int(s["n"]);cut=int(s["cut"]);t=float(s["t"]);state=s["u_active"];assert state.dtype==np.complex128
g=Compact(n,work,1);assert cut==g.cut and state.shape==(3,g.size)
need=3*n**3*16
if shutil.disk_usage(work).free<2*need+1024**3:raise RuntimeError("disk guard: insufficient lossless full-field expansion space")
tmp=work/"expanded.bin";u=np.memmap(tmp,dtype=complex,mode="w+",shape=(3,n,n,n))
for sl in g.chunks():
 k=g.k[:,sl].astype(np.int32);val=state[:,sl]
 u[:,k[0]%n,k[1]%n,k[2]]=val
 pos=k[2]>0
 u[:,(-k[0,pos])%n,(-k[1,pos])%n,(-k[2,pos])%n]=val[:,pos].conj()
u.flush();np.savez_compressed(out,u=u,n=n,cut=cut,t=t,nu=NU);del u;tmp.unlink()
print(dict(source_sha256=sha(source),expanded_sha256=sha(out),n=n,cut=cut,t=t,layout="full-complex",source_modes=g.size))
