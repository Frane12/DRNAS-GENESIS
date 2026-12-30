"""Independently audit the projected-tangent envelope and preserve the unstable FP32 cases."""
import csv
import io
import json
import sys
import zipfile
from pathlib import Path
import numpy as np


def audit(root, name):
    with (root/(name+'.zip.csv')).open() as f:
        rows = list(csv.DictReader(f))
    with (root/'results'/name/'steps.csv').open() as f:
        ref = list(csv.DictReader(f))
    with zipfile.ZipFile(root/(name+'.zip')) as z:
        bands = list(csv.DictReader(io.TextIOWrapper(z.open('lab/band_dynamics.csv'))))
    assert len(bands) == len(rows)*7
    failures = []
    ratios = []
    exits = []
    for k, (s, r) in enumerate(zip(rows, ref, strict=True)):
        U, Z, A, Y, nu, D = (float(s[key]) for key in ('U','Z','A','Y','nu','Dlab'))
        block = bands[7*k:7*k+7]
        m, z, flow = np.array([[2*float(b['E']), float(b['Z']), float(b['F'])]
                               for b in block if float(b['E'])>0]).T
        p = flow-nu*z
        coord = p / np.sqrt(m)
        skew = z / np.sqrt(m)
        res = A - skew@skew
        corr = .5*Y - skew@coord
        old = coord@coord + (corr**2/res if res>1.e-5*A else 0)
        if old>D*(1+1.e-5):
            failures.append(dict(k=k, ratio=old/D, variance_fraction=res/A, time=float(s['t'])))
        floor = max((nu*Z)**2/U,coord@coord+corr**2/(max(res,0)+.001*A))
        np.testing.assert_allclose(float(s['Dperp_floor']),floor,rtol=2.e-10)
        ratios.append(floor/float(r['Dperp']))
        lo, hi = float(s['I_perp_lo']), float(s['I_perp_hi'])
        x = float(r['I_perp'])
        exits.append(max(0,lo-x,x-hi))
        assert lo<=hi+1.e-12
    assert max(ratios)<=1+1.e-6 and max(exits)<1.e-6
    k = next(i for i,s in enumerate(rows) if int(s['falling_I']))
    t = [float(s['t']) for s in rows]
    lag={}
    for multiplier in [2,4]:
        j = next(i for i,s in enumerate(rows) if float(s['Z'])>=multiplier*float(rows[0]['Z']))
        lag[str(multiplier)]=[t[k-1]-t[j],t[k]-t[j-1]]
    last=rows[-1]
    nu,U,Z,D=(float(last[key]) for key in ('nu','U','Z','Dlab'))
    return dict(raw_FP32_fail=failures, max_floor_over_replay=max(ratios),
                max_excursion_outside_display=max(exits), numerical_tolerance=1.e-6,
                final_projected_range=[float(last['I_perp_lo']),float(last['I_perp_hi'])],
                final_energy_only_width=.5*np.log(U*D/(nu*Z)**2), first_fall_minus_Z_step=lag)


def field_controls():
    # Build the same test from actual complex Fourier coefficients rather than logs.
    from campaign import initial
    from replay import translation, ip
    rng = np.random.default_rng(20261230)
    report = {}
    for case in ('shear','asymmetric_reverse','mix','random'):
        g,u = initial(24,case)
        if case=='random':
            u = g.project(rng.normal(size=u.shape))
        f = g.rhs(u)
        r,c,rank,orth = translation(g,u,f)
        Lu = g.Lh(u)
        n = g.n
        wave = np.rint(n*np.fft.fftfreq(n))
        rad = sum(x**2 for x in np.meshgrid(wave,wave,wave,sparse=True))
        shell = np.searchsorted([4,16,64,256,1024,4096],rad,side='right')
        a = np.fft.fftn(u,axes=g.axes)
        residual = Lu.copy()
        base = 0.
        for b in range(7):
            v = np.fft.ifftn(a*(shell==b),axes=g.axes).real
            m = ip(v,v)
            if m==0:
                continue
            assert abs(ip(v,r)-ip(v,f)) < 1.e-11
            base += ip(v,f)**2/m
            residual -= ip(v,Lu)/m*v
        floor = base+ip(residual,f)**2/(ip(residual,residual)+.001*ip(Lu,Lu))
        D,Dr = ip(f,f),ip(r,r)
        assert abs(ip(residual,r)-ip(residual,f)) < 1.e-10
        assert floor<=Dr*(1+1.e-10) and Dr<=D*(1+1.e-10)
        report[case] = dict(floor=floor,Dperp=Dr,Dlab=D,rank=rank)
    return report


if __name__=='__main__':
    root=Path(sys.argv[1])
    out={n:audit(root,n) for n in ('base','half')}
    assert [r['k'] for r in out['half']['raw_FP32_fail']]==[1,2]
    out['full_field_checks']=field_controls()
    Path('bounds.json').write_text(json.dumps(out, indent=2, allow_nan=False)+'\n')
    phases={}
    for scene in (7,8):
        controls={}
        for factor in (1,2,4):
            path=root/'results'/(f'phase{scene}'+(f'_{factor}' if factor>1 else ''))
            controls[factor]=json.loads((path/'summary.json').read_text())
        assert len({x['source_zip_sha256'] for x in controls.values()})==1
        assert all(abs(x['t']-.12)<1e-10 and x['divisor']==k for k,x in controls.items())
        phases[scene]=controls
    Path('phase_controls.json').write_text(json.dumps(phases,indent=2,allow_nan=False)+'\n')
    print("PASS: projected envelope, adverse precision cases, time controls")
