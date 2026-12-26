"""Read-only postprocessing of the existing accepted N224 artifacts; no new DNS."""
import argparse, csv, hashlib, json, os
from pathlib import Path
import numpy as np
from scipy import fft
from full_mixed_stream import run, ks

def gram(path):
    # All quadratic modes and quartic integrals without extra radial cutoff.
    with np.load(path) as a:
        m=int(a['n']); cut=int(a['cut']); old=a['u'][:,:,:,:m//2+1]
    n=fft.next_fast_len(4*cut+2); n+=n%2; assert n>4*cut
    k=ks(n); q=sum(x*x for x in k); ix=fft.fftfreq(m,1/m).round().astype(int)%n
    U=np.zeros((3,n,n,n//2+1),complex)
    U[np.ix_(np.arange(3),ix,ix,np.arange(m//2+1))]=old
    del old
    mask=q<=cut**2; assert np.max(np.abs(U[:,~mask]))<1e-14
    U*=mask
    div=sum(kj*uj for kj,uj in zip(k,U))
    div*=np.divide(1,q,out=np.zeros_like(q),where=q>0)
    for i in range(3):U[i]-=k[i]*div
    del div,q,mask
    G=np.empty((3,3,n,n,n),dtype=np.float64)
    for i in range(3):
        for j in range(3):
            G[i,j]=fft.irfftn(1j*k[j]*U[i],s=(n,n,n),axes=(-3,-2,-1),norm='forward',workers=3)
    del U
    sums=np.zeros(6)
    for start in range(0,n,4):
        g=G[:,:,start:start+4].transpose(2,3,4,0,1)
        A=g@np.swapaxes(g,-1,-2); B=np.swapaxes(g,-1,-2)@g
        tr=np.trace(A,axis1=-2,axis2=-1); A0=A-tr[...,None,None]*np.eye(3)/3
        B0=B-tr[...,None,None]*np.eye(3)/3
        U0=(A0+B0)/4
        sums += [np.sum(tr),np.sum(A0*A0),np.sum(B0*B0),np.sum((A-B)**2),np.sum(U0*U0),np.sum(tr**2)]
    sums/=n**3
    Z,LA,LB,mismatch,U2,trace4=sums
    err=U2-(LA/4-mismatch/16)
    assert abs(LA-LB)<1e-8*max(1.,LA,LB) and abs(err)<1e-8*max(1.,U2,LA)
    return dict(gram_Z=Z,gram_left_deviatoric=LA,gram_right_deviatoric=LB,gram_misalignment=mismatch,gram_anisotropic_norm2=U2,gram_trace_fourth=trace4,gram_orientation_residual=err,gram_grid=n)

def main():
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');a=p.parse_args()
    root=Path(a.input); out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    terms=list(root.rglob('terminal.json'));assert len(terms)==1,terms
    terminal=json.loads(terms[0].read_text())
    root=terms[0].parent
    print('TERMINAL',json.dumps({k:v for k,v in terminal.items() if k not in ('accepted_h','rows')}),flush=True)
    rows=terminal['rows']
    assert len(terminal['accepted_h'])==terminal['accepted_steps']
    print('NATIVE_ROWS',json.dumps(rows),flush=True)
    for row in rows:
        meta=json.loads((root/f"state_{row['step']:06d}.json").read_text())
        path=root/f"state_{row['step']:06d}.npz"
        sha=hashlib.sha256(path.read_bytes()).hexdigest();assert sha==meta['checkpoint_sha256']
        assert meta['anchor_sha256']==terminal['anchor_sha256'] and meta['row']==row
        d=run(path)
        # Compare actual full reconstruction with saved native scalar diagnostics.
        for key in ('E','Z','D'):
            assert abs(d[key]-row[key])<1e-8*max(1.,abs(row[key])),(key,d[key],row[key])
        gd=gram(path);d.update(gd)
        assert abs(gd['gram_Z']-row['Z'])<1e-8*max(1.,row['Z'])
        d.update(native_row=row,sha256=sha,terminal_reason=terminal['reason'])
        q=out/f"state_{row['step']:06d}.json";tmp=q.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2));os.replace(tmp,q)
        print('AUDIT',json.dumps({k:d[k] for k in ('t','F0','gradient_B0_norm2','mixed_visc_pair','remaining_visc_after_quarter','visc_heat_residual','gram_anisotropic_norm2','gram_misalignment','gram_orientation_residual')}),flush=True)
    summary=[json.loads(f.read_text()) for f in sorted(out.glob('state_*.json'))]
    (out/'summary.json').write_text(json.dumps(summary,indent=2))
    print('COMPLETE',len(summary),flush=True)
if __name__=='__main__':main()
