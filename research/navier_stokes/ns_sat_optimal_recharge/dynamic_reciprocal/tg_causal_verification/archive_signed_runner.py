"""Audit archived checkpoints only. Selected actual anchor/mid/gate; no restart."""
from pathlib import Path
import argparse, csv, json, os, numpy as np
from archive_signed_sources import run,sha
ROOT=Path(__file__).resolve().parent.parent
N192=[
 ('n192-anchor',ROOT/'causal_segment6/archive/N192_t06045.npz','a6fc61a7d1b239a4f2f3c30d19fbd1568e9bb05332623936e199c6483f0b7ee5'),
 ('n192-gate',ROOT/'causal_segment7/archive/N192_gate.npz','1a71e72cf0088b251462056e7946b6719210564485c4d864889b5944ec5131c6'),
 ('n192-half-gate',ROOT/'causal_segment7/archive/N192_half_gate.npz','58c4d743b31f4e47522995fad8e9f87d7ffbd305d39aaffe320ecc93440d992b')]
def atomic(path,d):
    tmp=path.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2));os.replace(tmp,path)
def compact(p,out,h):
    with open(out,'wb') as f:
        for part in sorted(p.parent.glob(p.name+'.part*')):
            with open(part,'rb') as src:
                for block in iter(lambda:src.read(2**20),b''):f.write(block)
    assert sha(out)==h,(p,h,sha(out))
    with np.load(out) as a:
        meta=json.loads(str(a['meta_json']))
        assert str(a['original_sha'])==meta['checkpoint_sha256']
        # Reconstruct Hermitian full Fourier ordering only to check exact byte SHA.
        half=a['half'];n=int(a['n']);ix=(-np.arange(n))%n
        import hashlib
        u=np.empty((3,n,n,n),complex);u[:,:,:,:n//2+1]=half
        u[:,:,:,n//2+1:]=np.conj(half[:,ix][:,:,ix][:,:,:,1:n//2][:,:,:,::-1])
        actual=hashlib.sha256(np.ascontiguousarray(u).view(np.uint8)).hexdigest()
        assert actual==str(a['fourier_sha'])
        del u
    return meta
def selected(root):
    terms=list(root.rglob('terminal.json'));assert len(terms)==1,terms
    d=json.loads(terms[0].read_text());root=terms[0].parent
    rows=d['rows'];assert len(rows)>=3
    for i,tag in [(0,'anchor'),(len(rows)//2,'mid'),(len(rows)-1,'gate')]:
        row=rows[i];p=root/f"state_{row['step']:06d}.npz";m=json.loads(p.with_suffix('.json').read_text())
        assert m['row']==row and m['anchor_sha256']==d['anchor_sha256']
        assert sha(p)==m['checkpoint_sha256']
        yield tag,p,m
def check_and_audit(tag,p,meta,out,workdir):
    d=run(p,workdir)
    row=meta['row']
    assert abs(d['t']-float(row['t']))<1e-14
    for k in ('E','Z','P','D','H'):
        a=d.get(k);b=row.get(k)
        if a is not None and b is not None:assert abs(a-b)<1e-8*max(1.,abs(b)),(tag,k,a,b)
    d.update(tag=tag,native_row=row,native_reason=meta.get('reason'),native_checkpoint_sha256=meta['checkpoint_sha256'])
    atomic(out/(tag+'.json'),d)
    keys=('tag','t','H','Hprime','Pprime_stretch','Pprime_pressure','Pprime_visc_curl','Pprime_visc_strain','Dprime','F0','F0prime_direct','nonlinear_source','transport_comm','nl_pressure_joint','joint_heat','mixed_visc_pressure','mixed_visc_strain','gram_anisotropic_norm2','gram_normprime_half_deformation','gram_normprime_half_rotation','gram_normprime_half_pressure','gram_normprime_half_viscosity','gram_rate_residual','Pprime_residual','F0prime_residual','gram_raw_sample_max','gradient_half_dot_direct','gradient_half_dot_reconstructed','gradient_tangent_residual','centroid_kappa','centroid_kappa_prime_direct','centroid_nl_pressure_cubic','centroid_nl_pressure_joint','centroid_nl_deformation','centroid_nl_rotation','centroid_transport_comm','centroid_transport_strain','centroid_joint_heat','centroid_mixed_visc_pressure','centroid_mixed_visc_strain','centroid_residual')
    print('SIGNED_AUDIT',json.dumps({k:d[k] for k in keys}),flush=True)
    return d
def main():
    p=argparse.ArgumentParser();p.add_argument('lane',choices=('n192','primary','half'));p.add_argument('--input',default='inputs');p.add_argument('--out',default='audit');p.add_argument('--workdir',default='.')
    a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    results=[]
    if a.lane=='n192':
        for tag,p0,h in N192:
            path=Path(a.workdir)/(tag+'.npz');m=compact(p0,path,h)
            results.append(check_and_audit(tag,path,m,out,a.workdir));path.unlink()
    else:
        for tag,path,m in selected(Path(a.input)):
            results.append(check_and_audit(f'n224-{a.lane}-{tag}',path,m,out,a.workdir))
    atomic(out/'summary.json',results)
    keys=[k for k in results[0] if not isinstance(results[0][k],(dict,list))]
    with open(out/'summary.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows([{k:d[k] for k in keys} for d in results])
    import matplotlib;matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    t=[r['t'] for r in results]
    groups=[('Pprime_stretch','Pprime_pressure','Pprime_visc_curl','Pprime_visc_strain','Hprime'),('gram_normprime_half_deformation','gram_normprime_half_rotation','gram_normprime_half_pressure','gram_normprime_half_viscosity','gram_normprime_half_direct'),('nonlinear_source','joint_heat','mixed_visc_pressure','mixed_visc_strain','F0prime_direct'),('grad_nl_pressure_cubic','grad_nl_pressure_joint','grad_nl_deformation','grad_nl_rotation','grad_transport_comm','grad_transport_strain','grad_joint_heat','grad_mixed_visc_pressure','grad_mixed_visc_strain','gradient_half_dot_direct'),('centroid_nl_pressure_cubic','centroid_nl_pressure_joint','centroid_nl_deformation','centroid_nl_rotation','centroid_transport_comm','centroid_transport_strain','centroid_joint_heat','centroid_mixed_visc_pressure','centroid_mixed_visc_strain','centroid_kappa_prime_direct')]
    fig,axes=plt.subplots(5,1,figsize=(12,22),sharex=True)
    for ax,group in zip(axes,groups):
        for k in group:ax.plot(t,[r[k] for r in results],marker='o',label=k)
        ax.axhline(0,color='k',linewidth=.5);ax.legend(fontsize=8);ax.set_yscale('symlog',linthresh=1e-3);ax.grid(alpha=.2)
    axes[-1].set_xlabel('Actual saved time');fig.suptitle('Signed instantaneous continuum tangent at archived samples; not a new trajectory')
    fig.tight_layout();fig.savefig(out/'signed_sources.png',dpi=150)
    print('COMPLETE',len(results),flush=True)
if __name__=='__main__':main()
