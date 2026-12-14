"""Frozen FT31-J snapshots, same field for both ledgers. No new evolution."""
import hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
from check01 import ledger
HASH={'n96':'d34b613ff4855ad58b10a9323a3cbbfb06b29cee5a9e1584f98a1a5a88bff7ff','n96fine':'2cf7e60e422af8440f44324308bc4d80a535d0bd2abcbf2ab302da74fc8634be','n128fine':'bf51f89b014e320c423e9264eff5f1b9de6e3f84d9f525f280a554a5ce9a2bb1'}
rows=[]
for tag,digest in HASH.items():
    path=Path('frozen')/f'ft31j-{tag}.zip'
    with path.open('rb') as f:assert hashlib.file_digest(f,'sha256').hexdigest()==digest
    with zipfile.ZipFile(path) as z:
        names=[s for s in z.namelist() if s.endswith('.npz') and '9.10000' in s]
        assert len(names)==1,(tag,names)
        with np.load(io.BytesIO(z.read(names[0])),allow_pickle=False) as dat:
            n=int(dat['n']);nu=float(dat['nu']);t=float(dat['t']);half=dat['V']/n**3
    assert abs(t-9.1)<1e-8 and abs(nu-.003)<1e-12
    u=np.fft.irfftn(half,s=(n,n,n),axes=(-3,-2,-1),norm='forward')
    row=ledger(u,nu,matrix=False);row.update(tag=tag,t=t);rows.append(row)
    print('DOUBLE_LEDGER_FIELD',json.dumps(row),flush=True)
Path('archive01.json').write_text(json.dumps({'rows':rows,'scope':'frozen periodic sampled layer and spectral totals; no new DNS or R3 proof','global_R3':'OPEN'},indent=2,allow_nan=False)+'\n')
