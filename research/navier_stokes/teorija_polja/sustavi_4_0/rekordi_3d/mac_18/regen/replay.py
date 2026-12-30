"""Independent FP64 MAC18 replay. Only initial velocity and recorded dt drive SSPRK3."""
import argparse
import csv
import hashlib
import io
import json
import sys
import zipfile
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'mobile64'))
from forecast import MAC, ip


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def load(path):
    with zipfile.ZipFile(path) as a:
        check(len(set(a.namelist())) == len(a.namelist()), 'duplicate paths')

        def table(name):
            file = a.getinfo('lab/' + name + '.csv')
            check(file.file_size < 64 << 20, 'oversize CSV')
            return list(csv.DictReader(io.TextIOWrapper(a.open(file))))

        check(a.getinfo('lab/transit.txt').file_size<=8192, 'oversize metadata')
        cfg = dict(s.split('=', 1) for s in a.read('lab/transit.txt').decode().splitlines() if '=' in s)
        check(cfg['format'] == 'MAC18' and cfg['Z'] == 'full' and cfg['fields_included'] == 'true'
              and cfg['missed'] == '0' and not cfg['issue'], 'incomplete MAC18 series')
        rows, fields = table('feedback'), table('record_fields')
        check(len(rows) == int(cfg['last_k']) + 1 and len(fields) == int(cfg['fields']), 'count')
        n = round((int(fields[0]['bytes']) / 16) ** (1 / 3))
        nu = float(cfg['nu_fp32'])
        check(16 <= n <= 160 and n % 2 == 0 and nu > 0 and np.isfinite(nu), 'config')
        t = 0.
        for i, row in enumerate(rows):
            step = float(row['dt'])
            check(int(row['k']) == i and (step > 0 if i else step == 0)
                  and abs((float(row['t']) - t) - step) < 1e-10, 'time grid')
            t = float(row['t'])
        samples = {}
        for record in fields:
            k = int(record['k'])
            check(0 <= k < len(rows) and record['status'] == 'ok' and
                  abs(float(record['t']) - float(rows[k]['t'])) < 1.e-10, 'field timestamp')
            entry = a.getinfo('lab/' + record['file'])
            count = int(record['components'])
            check(count in (3, 4) and entry.file_size == int(record['bytes']) == 4*count*n**3,
                  'field shape')
            raw = a.read(entry)
            check(hashlib.sha256(raw).hexdigest() == record['sha256'], 'field SHA256')
            samples[k] = np.frombuffer(raw, '<f4', 3*n**3).reshape(3, n, n, n)
        check(fields[0]['role'] == 'initial' and int(fields[0]['k']) == 0, 'missing initial state')
        return MAC(n, nu), rows, samples


def derivative(grid, u, f):
    # Polarisation retains pressure via the same projection as the field.
    return grid.advect(u, f) + grid.advect(f, u) - grid.nu*grid.Lh(f)


def shift(v, i, h):
    return (np.roll(v, -1, i) - np.roll(v, 1, i)) / (2*h)


def translation(grid, u, f):
    # Relative singular-value tolerance in the Gram eigenspace. Report rank.
    g = np.stack([shift(u, i, grid.h) for i in (-1, -2, -3)]).reshape(3, -1)
    gram = g @ g.T / grid.n**3
    vals, vecs = np.linalg.eigh(gram)
    keep = vals > 1e-12 * vals[-1]
    p = vecs[:, keep]
    c = -p @ ((p.T @ (g @ f.ravel() / grid.n**3)) / vals[keep])
    r = f + (c @ g).reshape(f.shape)
    return r, c, int(keep.sum()), float(np.max(abs(g @ r.ravel())) / grid.n**3)


def point(grid, u, f, full=True):
    nu = grid.nu
    Lu = grid.Lh(u)
    U, Z, A = ip(u, u), ip(u, Lu), ip(Lu, Lu)
    Y = 2*ip(Lu, f)
    hat = np.fft.rfftn(u, axes=grid.axes)
    C = ip(u, np.fft.irfftn(hat*np.sqrt(grid.L), axes=grid.axes, s=u.shape[1:]))
    Q = U*Z
    W = C*(1 - C**2/Q)
    D = ip(f, f)
    r, c, rank, orth = translation(grid, u, f)
    Dr = ip(r, r)
    check(min(Q, Z, D, Dr) > 0, 'zero state or degenerate tangent')
    out = dict(U=U, Z=Z, Y=Y, Q=Q, A=A, kappa=U*A/Z**2, C=C, W=W,
               Dlab=D, Dperp=Dr, shift_fraction=1-Dr/D, rank=rank, orth=orth)
    if not full:
        return out
    # r' = f' + sum c_i G_i f + sum c'_i G_i u. Last term is orthogonal to r.
    j = derivative(grid, u, f)
    tangent = j + sum(q*shift(f, i, grid.h) for q, i in zip(c, (-1, -2, -3)))
    lab = -ip(f, j)/D + 3*nu*Z/U
    intrinsic = -ip(r, tangent)/Dr + 3*nu*Z/U
    # The centered differences do NOT generate continuous symmetries of this lattice.
    naive = (nu*ip(r, grid.Lh(r))-ip(r, grid.advect(r, u)))/Dr + 3*nu*Z/U
    return dict(out, Gamma_lab=lab, Gamma_perp=intrinsic,
                lattice_correction=intrinsic-naive, energy_defect=ip(u, f)+nu*Z,
                Zpp=2*(ip(f, grid.Lh(f))+ip(Lu, j)))


def execute(grid, rows, states, factor):
    u = grid.project(states[0].astype(float))
    start = hashlib.sha256(states[0].tobytes()).hexdigest()
    series = []
    errors = {}
    failed = []
    t = 0.
    for i, row in enumerate(rows):
        dt = float(row['dt'])/factor
        for sub in range(factor if i else 1):
            if i:
                v = u + dt*f
                v = .75*u + .25*(v + dt*grid.rhs(v))
                u = u/3 + 2/3*(v + dt*grid.rhs(v))
                t += dt
            f = grid.rhs(u)
            d = point(grid, u, f)
            for tag in ('lab', 'perp'):
                D = 'D'+tag
                a = series[0] if series else d
                d['I_'+tag] = 1.5*np.log(a['U']/d['U'])+.5*np.log(a[D]/d[D])
                k = 'Gamma_'+tag
                d['quad_'+tag] = (series[-1]['quad_'+tag]+dt*(d[k]+series[-1][k])/2 if i else 0.)
            series.append(dict(t=t, **d))
        if i in states:
            delta = u-states[i]
            errors[i] = np.sqrt(ip(delta, delta)/ip(u, u))
        if abs(d['Z']-float(row['Z'])) > 5.e-4*max(1., d['Z']):
            failed.append(i)
    def values(k):
        return np.array([s[k] for s in series])
    def first(k):
        v = values(k)
        return [series[int(np.argmax(v >= v[0]*2**m))]['t']
                for m in range(1, int(np.log2(v.max()/v[0]))+1)]
    report = dict(scope='MAC18_NUMERICAL_ONLY', N=grid.n, nu=grid.nu, divisor=factor,
                  source_velocity_sha256=start, samples=len(series), t=t, match_rel_L2=errors,
                  warnings_Z=failed, C_hits=first('C'), Z_hits=first('Z'),
                  max_shift_fraction=values('shift_fraction').max(),
                  max_correction=abs(values('lattice_correction')).max(),
                  max_energy_defect=abs(values('energy_defect')).max(),
                  max_orth=abs(values('orth')).max(), C_ratio=series[-1]['C']/series[0]['C'],
                  W_final=series[-1]['W'], Z_ratio=series[-1]['Z']/series[0]['Z'])
    for tag in ('lab','perp'):
        g = values('Gamma_'+tag)
        report[tag] = dict(endpoint=series[-1]['I_'+tag], integral=series[-1]['quad_'+tag],
                           quadrature_max=abs(values('I_'+tag)-values('quad_'+tag)).max(),
                           brackets=[[series[i]['t'], series[i+1]['t']]
                                     for i in np.flatnonzero(g[1:]*g[:-1] < 0)],
                           rank_change=len(set(values('rank')))>1)
    return series, report


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('source', type=Path)
    p.add_argument('output', type=Path)
    p.add_argument('--divide', type=int, default=1, choices=[1, 2, 4])
    args = p.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    data, summary = execute(*load(args.source), args.divide)
    with (args.output/'steps.csv').open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=data[0].keys(), lineterminator='\n')
        writer.writeheader()
        writer.writerows(data)
    summary['source_zip_sha256'] = hashlib.sha256(args.source.read_bytes()).hexdigest()
    result = json.dumps(summary, indent=2, allow_nan=False)
    (args.output/'summary.json').write_text(result+'\n')
    print(result)
