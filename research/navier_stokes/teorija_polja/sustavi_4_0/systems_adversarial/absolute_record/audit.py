"""Recontract archived zone data, then test independent native full-field histories."""
import csv
import hashlib
import io
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / 'spatial_zone_replay'
sys.path.insert(0, str(SRC))
from mm_cycle_audit import dissect, read_dense, get

NU = .002
NS = (96, 128, 160)
BANDS = 'LMH'
START = 35.09538550185524
STOP = 38.935385501855386


def avg(a):
    return (a[1:]+a[:-1])/2


def err(a):
    return float(np.max(np.abs(a)))


def close(x, y, tol=2e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def tg_initial(n):
    return .375*np.sinc(1/n)**2


def ledger(s, r):
    # The first column index is time. R is supplied independently of the storage.
    w = 1/(1+np.log(r/r[0]))
    phi = w/r
    q = s/r[:, None]
    direct = np.diff(s, axis=0)*phi[1:, None]
    front = q[:-1]*(w[1:]*(1-r[:-1]/r[1:]))[:, None]
    rest = np.diff(q, axis=0)*w[1:, None]
    sbp = q[-1]*w[-1]-q[0]*w[0]-q[:-1].T@np.diff(w)
    close(rest.sum(0), sbp)
    assert np.min(front) >= -1e-14 and abs(sbp).sum() <= 2+1e-11
    defect = err(direct-front-rest)
    assert defect < 3e-14
    return dict(W_right=direct.sum(0), A=front.sum(0), B=sbp, defect=defect,
                L=np.log(1/w[-1]), abs_sum_B=abs(sbp).sum())


def archive(n, method='minmod'):
    stride = 2 if method == 'minmod' else 1
    data = get(f'channels_{n}_{method}_{stride}.json')
    rows = data['rows']
    def col(k):
        return np.array([r[k] for r in rows])
    t, z, h = col('t'), col('Z_zone'), col('Z_H')
    label = col('label_flux')
    c, p, v = col('channel'), col('pressure_channel'), col('visc_zone')
    marker = np.stack((label, -label), axis=1)
    rates = c.sum(2)+v+marker
    close(z.sum(1), h)
    close(rates, col('material_rate'))
    close(rates.sum(1), col('Y_H'))
    close(p.sum((1, 2)), 0)
    # Symmetric discrete product identity with strict spatial cancellation.
    shares = z/h[:, None]
    storage = avg(shares)*np.diff(h)[:, None]
    movement = avg(h)[:, None]*np.diff(shares, axis=0)
    close(storage+movement, np.diff(z, axis=0))
    close(movement.sum(1), 0)
    def integ(a):
        return np.trapezoid(a, x=t, axis=0)
    out = dict(knots=len(h), Z0=tg_initial(n), dH=h[-1]-h[0], dZones=z[-1]-z[0],
               shared_high_change=storage.sum(0), pure_spatial=movement.sum(0),
               C=integ(c), pressure_in_C=integ(p), V=integ(v), label=integ(marker),
               integrated_rate=integ(rates), direct_minus_trap=z[-1]-z[0]-integ(rates),
               high_only_clock=ledger(z, np.maximum.accumulate(h)),
               high_only_updates=np.count_nonzero(np.diff(np.maximum.accumulate(h)) > 0),
               high_negative_increments=np.count_nonzero(np.diff(h) < 0))
    if method != 'minmod':
        return out
    full = read_dense() if n == 128 else get(f'multilevel_{n}_minmod.json')
    assert full['band_edges'] == [0, 4, 16, 'infinity']
    table = []
    for row in full['rows']:
        check = dissect(row, n)
        k = np.argmin(abs(t-row['t']))
        close(t[k], row['t'])
        close(row['high_channel'], c[k])
        close(row['high_pressure'], p[k])
        band = np.array(row['SZ']).sum((0, 2))
        source = np.array(row['CZ']).sum((0, 1, 3, 4, 5))
        loss = -np.array(row['VZ']).sum((0, 2))
        close(band[2], h[k])
        close(band.sum(), check['Z'])
        close(source[2]-loss[2], col('Y_H')[k])
        close((source-loss).sum(), check['Y'])
        table.append(dict(t=row['t'], Z=check['Z'], P=source, D=loss, Y=source-loss,
                          zones=z[k], H=band[2], Y_total=check['Y'],
                          MMH=check['MM_to_H'], MM_cycle=check['cycle'],
                          full_checks=row['checks']))
    ts = np.array([b['t'] for b in table])
    def values(k):
        return np.array([b[k] for b in table])
    # At recorded full knots, a past TG initial value already exceeds every Z.
    # This proves zero new sample records here, not the value of the prior peak.
    assert max(values('Z')) < tg_initial(n)
    out.update(full=table, full_knots=len(table), total_sample_updates=0,
               full_negative_rates=int((values('Y_total') < 0).sum()),
               peak_Z_in_full_knots=max(values('Z')),
               full_trap={k: np.trapezoid(values(k), x=ts, axis=0)
                          for k in ('P', 'D', 'Y', 'MMH', 'MM_cycle')},
               full_dZ=values('Z')[-1]-values('Z')[0])
    return out


def read(key):
    u = np.genfromtxt(HERE/'data'/f'{key}.csv', names=True, delimiter=',')
    sub = int(key[-1])
    pre = 0 if key.startswith('seed') else 1800*sub
    assert len(u) == pre+128*sub+1
    close(u['step'], np.arange(len(u)))
    close(u['t'][pre], START)
    close(u['t'][-1], STOP)
    close(u['R'], np.maximum.accumulate(u['Z']))
    close(u['Y'], u['P']-u['D'])
    return u


def history(n, sub):
    raw = read(f'tg_{n}_{sub}')
    z, t, r = (raw[k] for k in ('Z', 't', 'R'))
    close(z[0], tg_initial(n))
    close(raw['E'][0], .125)
    i = np.argmax(z)
    advances = np.diff(r) > 0
    updates = np.flatnonzero(advances)
    switches = np.flatnonzero(np.diff(np.r_[False, advances, False]))
    def account(x, time):
        return np.trapezoid(x, x=time, axis=0)
    out = dict(R=r[-1], peak_t=t[i], peak_Z0_ratio=r[-1]/z[0], dt_early=t[1],
               dt_late=t[-1]-t[-2], updates=len(updates),
               advancing_runs_steps=switches.reshape(-1, 2),
               all_Z=ledger(z[:, None], r),
               E_defect=raw['E'][-1]-raw['E'][0]+2*NU*account(z, t),
               Z_defect=z[-1]-z[0]-account(raw['Y'], t),
               max_div=err(raw['div']), max_kinetic_work=err(raw['work']),
               max_prms=max(raw['prms']))
    a = raw[raw['band'] == 1]
    cols = ('Z','P','D')
    for k in cols:
        out['max_partition_'+k] = err(a[k]-sum(a[k+b] for b in BANDS))
        assert out['max_partition_'+k] < 5e-10
    time, record, K = (a[k] for k in ('t','R','K'))
    rho = np.log(record/z[0])
    phi = 1/(record*(1+rho))
    late = time >= START-1e-10
    out['late_updates'] = np.count_nonzero(np.diff(record[late]) > 0)
    out['late_max_Z'] = max(a['Z'][late])
    out['max_tail_D_fraction'] = max(a['tailD']/a['D'])
    out['late_dZ']=a['Z'][-1]-a['Z'][late][0]
    out['joint_bands'] = ledger(np.column_stack([a['Z'+k] for k in BANDS]), record)
    for k in (*BANDS, 's'):
        H, P, D = (a[c+k] for c in cols)
        direct = np.dot(avg(phi), np.diff(H))
        prod, visc = account(phi*P, time), account(phi*D, time)
        mask = np.dot(avg(phi*a['dZsdK']), np.diff(K)) if k == 's' else 0.
        growth = np.diff(record) > 0
        late_change = H[-1]-H[late][0]
        out[k] = dict(ledger(H[:, None], record), W_mid=direct,
                      W_mid_on_advancing_cells=(avg(phi)*np.diff(H))[growth].sum(),
                      W_mid_on_other_cells=(avg(phi)*np.diff(H))[~growth].sum(),
                      weighted_P=prod, weighted_D=visc, moving=mask,
                      direct_minus_physics=direct-(prod-visc+mask),
                      late_change=late_change, late_P=account(P[late],time[late]),
                      late_D=account(D[late],time[late]),
                      late_Y_trap=account((P-D)[late],time[late]),
                      late_declines=np.count_nonzero(np.diff(H[late]) < 0))
    # Nearest band knots around the change of sign straddling the main peak.
    j = np.flatnonzero((a['Y'][:-1] > 0) & (a['Y'][1:] <= 0))
    lo = j[np.argmin(abs(avg(time)[j]-t[i]))]
    def delta(k):
        return np.array([a[k+b][lo+1]-a[k+b][lo] for b in BANDS])
    out['crossing'] = dict(t=time[lo:lo+2], Y=a['Y'][lo:lo+2],
                           dP=delta('P'), minus_dD=-delta('D'), dY=delta('P')-delta('D'))
    close(sum(out['crossing']['dY']), np.diff(out['crossing']['Y'])[0])
    return out


def seed():
    a = read('seed_96_1')
    a = a[a['band'] == 1]
    ch = get('channels_96_minmod_2.json')['rows']
    knots = get('multilevel_96_minmod.json')['rows']
    t = np.array([b['t'] for b in knots])
    ix = [np.argmin(abs(a['t']-s)) for s in t]
    close(a['t'][ix], t)
    close(a['t'], [b['t'] for b in ch])
    return dict(nH=len(ch), nZ=len(ix),
                max_H_error=err(a['ZH']-[b['Z_H'] for b in ch]),
                max_YH_error=err(a['PH']-a['DH']-[b['Y_H'] for b in ch]),
                max_Z_error=err(a['Z'][ix]-[np.sum(b['SZ']) for b in knots]),
                max_Y_error=err(a['Y'][ix]-[dissect(b,96)['Y'] for b in knots]))


def comparison(h, s):
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator='\n')
    writer.writerow(['kind', 'first', 'second', 'quantity', 'absolute_delta',
                     'relative_to_second', 'threshold', 'status'])
    def test(kind, l, r, k, v, w, tol):
        rel = abs(v-w)/max(abs(w), 1e-14)
        status = ('FAIL_SMALL' if abs(w) < 1e-14 else 'FAIL_SIGN' if v*w <= 0
                  else 'FAIL' if rel > tol else 'PASS')
        writer.writerow([kind,l,r,k,abs(v-w),rel,tol,status])
    for n in NS:
        for i in [1,2]:
            if i == 1:
                pairs = [('time',f'{n}_1',f'{n}_2')]
            else:
                pairs = []
            if n != 160:
                pairs += [('space',f'{n}_{i}',f'{n+32}_{i}')]
            for kind,l,r in pairs:
                test(kind,l,r,'R',h[l]['R'],h[r]['R'],.01)
                test(kind,l,r,'late_high_increment',h[l]['H']['late_change'],
                     h[r]['H']['late_change'],.05)
    for k in ['max_H_error','max_Z_error']:
        writer.writerow(['seed','96_1','archive',k,s[k],'',1e-10,
                         'PASS' if s[k] < 1e-10 else 'FAIL'])
    return stream.getvalue()


def independent_core():
    # Multiple late returns, changing number of occupied labels, split and jump.
    # Algebraic test fixtures only. No NS conclusion inferred from such data.
    from fractions import Fraction as F
    R, Z = 1, [1,2,1,2,2,3,1,4,2,4,1]
    prev = [F(1),F(0),F(0)]
    rest = [F(0)]*3
    for j,z in enumerate(Z[1:], 1):
        p = [F(0)]*3
        p[j%3] = F(z,2)
        p[(j+1)%3] = F(z,(j%3)+2)
        r = max(z,R)
        w = F(1,r)
        for k in range(3):
            b = w*(p[k]/r-prev[k]/R)
            a = w*prev[k]/R*(1-F(R,r))
            assert w*(p[k]-prev[k])/r == a+b and a >= 0
            rest[k] += b
        assert sum(map(abs,rest)) <= 2
        R,prev = r,p
    # Derivative of the squared smooth multiplier, sampled away from both edges.
    rad = np.array([1., 3.2, 3.5, 3.9, 6.])
    def mask(K):
        x = np.clip(4*rad/K-3, 0, 1)
        return x*x*(3-2*x)
    x = np.clip(rad-3, 0, 1)
    close((mask(4.00001)-mask(3.99999))/2e-5, -24*x*(1-x)*rad/16, 1e-9)


def main():
    independent_core()
    arc = {str(n): archive(n) for n in NS}
    arc['128_upwind'] = archive(128,'upwind')
    histories = {f'{n}_{i}':history(n,i) for n in NS for i in (1,2)}
    s = seed()
    files = [*sorted((HERE/'data').glob('*.csv')), HERE/'measure.inc', HERE/'advance.inc',
             HERE/'build_replay.py', HERE/'PLAN.md', SRC/'tg_stages.cpp', SRC/'mm_cycle_audit.py',
             HERE.parents[1]/'zajednicka_ograda/inputs/late_seed.zip',
             *sorted(SRC.glob('multilevel_*.json')), *sorted(SRC.glob('channels_*.json'))]
    sha = {str(f.relative_to(HERE.parents[1])):hashlib.sha256(f.read_bytes()).hexdigest()
           for f in files}
    outputs = {'balances.json':json.dumps(dict(archive=arc, control=histories, seed=s),
                                          default=lambda v:v.tolist(), allow_nan=False,indent=2)+'\n',
               'controls.csv':comparison(histories,s), 'inputs.json':json.dumps(sha, indent=2)+'\n'}
    for name,value in outputs.items():
        path = HERE/name
        if '--write' in sys.argv:
            path.write_text(value)
        else:
            assert path.read_text()==value, f'Result changed: {name}'
    print(s)
    print(outputs['controls.csv'])
    print('Ledgers reproduced. FAIL rows are retained resolution tests.')


if __name__ == '__main__':
    main()
