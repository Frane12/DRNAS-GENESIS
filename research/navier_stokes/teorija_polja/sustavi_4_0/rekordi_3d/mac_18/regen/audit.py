"""Independent checks for the Android observer. Both ZIPs and the replay output stay local."""
import csv
import hashlib
import json
import os
import struct
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
import numpy as np
from campaign import initial
from replay import point, translation


def files(work):
    results = {}
    for case in ('shear','asymmetric_reverse','mix','odd','random'):
        grid,u=initial(24,case)
        if case=='random':
            u=grid.project(np.random.default_rng(9001).normal(size=u.shape))
        field=work/(case+'.field')
        field.write_bytes(struct.pack('>id',grid.n,grid.nu)+u.astype('>f8').tobytes())
        f=grid.rhs(u)
        obs=point(grid,u,f)

        def log_rate(t):
            v=u+t*f
            w=grid.rhs(v)
            r=translation(grid,v,w)[0]
            return -1.5*np.log(np.sum(v*v))-.5*np.log(np.sum(r*r))
        h=2.e-6
        slope=(log_rate(h)-log_rate(-h))/(2*h)
        np.testing.assert_allclose(slope,obs['Gamma_perp'],atol=2.e-8)
        results[case]=(field,obs,slope)
    return results


def fixtures(archive,work):
    # No extraction of user-supplied paths.
    local=work/'mobile.local'
    directory=work/'mobile.local.lab'
    directory.mkdir()
    with zipfile.ZipFile(archive) as z:
        local.write_bytes(z.read('history.csv'))
        for key in ('feedback.csv','band_dynamics.csv','record_fields.csv',
                    *[Path(f).name for f in z.namelist() if f.startswith('lab/field_r') and f.endswith('.f32')]):
            (directory/key).write_bytes(z.read('lab/'+key))
        bad=[]
        for i in range(3):
            dst=work/f'{i}.bad'
            with zipfile.ZipFile(dst,'w') as bundle:
                for key in ('history.csv','lab/transit.txt','lab/feedback.csv','lab/band_dynamics.csv',
                            'lab/record_fields.csv','lab/field_r0_initial.f32'):
                    payload=z.read(key)
                    if i==0 and key=='lab/feedback.csv':
                        payload=b'\n'.join(payload.split(b'\n')[:-2])
                    if i==1 and key=='lab/field_r0_initial.f32':
                        payload=bytes([payload[0]^1])+payload[1:]
                    if i==2 and key=='lab/band_dynamics.csv':
                        payload=payload.replace(b'\n0,0.0,0,',b'\n1,0.0,0,',1)
                    bundle.writestr(key,payload)
            bad.append(dst)
    return [local]+bad


def main(root):
    report={'scope':'MAC18_NUMERICAL_ONLY','controls':{},'tangents':{}}
    with tempfile.TemporaryDirectory() as tmp:
        work=Path(tmp)
        f=files(work)
        cmds=['java','-jar',str(root/'ecj.jar'),'-17','-proc:none','-d',str(work),
              'app/History.java','app/Spectrum.java','app/Tangent.java','Check.java']
        subprocess.run(cmds,check=True)
        args=fixtures(root/'base.zip',work)+[v[0] for v in f.values()]+[root/'base.zip',root/'half.zip']
        subprocess.run(['java','-cp',str(work),'hr.drnas.regen.Check',*args],check=True)
        for key,(field,obs,slope) in f.items():
            got=np.loadtxt(str(field)+'.txt')
            expected=[obs[k] for k in ('Gamma_lab','Gamma_perp','rank','Dlab','Dperp')]+[0.,0.]
            np.testing.assert_allclose(got,expected,rtol=2e-10,atol=2e-11)
            report['tangents'][key]=dict(java=got.tolist(),expected=expected,perp_fd=slope)
    for i,name in enumerate(('base','half')):
        summary=json.loads((root/'results'/name/'summary.json').read_text())
        archive=root/(name+'.zip')
        if hashlib.sha256(archive.read_bytes()).hexdigest()!=summary['source_zip_sha256']:
            raise ValueError('replay input mismatch')
        with (root/(name+'.zip.csv')).open() as a,(root/'results'/name/'steps.csv').open() as b:
            rows,ref=list(csv.DictReader(a)),list(csv.DictReader(b))
        def vec(rr,k):
            return np.array([float(r[k]) for r in rr])
        np.testing.assert_allclose(vec(rows,'t'),vec(ref,'t'),atol=1.e-10)
        C=vec(ref,'C')
        if not (np.all(C>=vec(rows,'C_lo')-1.e-5) and np.all(C<=vec(rows,'C_hi')+1.e-5)):
            raise ValueError('outside moment envelope')
        err=float(max(abs(vec(rows,'I_lab')-vec(ref,'I_lab'))))
        if err>1e-6 or summary['C_hits'] or len(summary['Z_hits'])!=2:
            raise ValueError('trajectory mismatch')
        ix=[j for j,v in enumerate(rows) if v['C_fft']]
        assert len(ix)==7
        diffs={}
        for java,py in (('C_fft','C'),('Gamma_lab_point','Gamma_lab'),('Gamma_perp_point','Gamma_perp')):
            diffs[java]=max(abs(float(rows[j][java])-float(ref[j][py])) for j in ix)
            if diffs[java]>2.e-5: raise ValueError(java)
        flags=vec(rows,'quality_or')>0
        mask=(vec(rows,'mask_Q_compression_peak')==7)&(vec(rows,'falling_I')==1)
        clean=mask & ~flags & ~np.roll(flags,1)
        report['controls'][name]=dict(summary=summary,peak_C_over_initial=C.max()/C[0],
             max_I_difference=err,point_errors=diffs,flagged=int(flags.sum()),
             jointly_growing_and_falling_I=int(mask.sum()),joint_without_warnings=int(clean.sum()),
             delta_t_joint=float(np.sum(np.diff(vec(rows,'t'))[mask[1:]])))
    report['fixtures']=['gap rejected','bad digest rejected','shifted shell rejected',
                        'anonymous demos parsed','rank 1 and rank 3','local series parsed','FFT 16,32,48,64,96']
    Path('audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print("PASS: observer, velocity SHA, full replay, ranks, centered derivative, controls")


if __name__=='__main__':
    main(Path(sys.argv[1]).resolve())
