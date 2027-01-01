"""GENESIS. Search a fixed, inspectable family on chronological training prefixes.
All channels refer to the same physical time. No pooled trajectories or test fitting.
"""
import numpy as np
from .trajectory import three_time

PREDICTORS = ('middle_Y', 'turning', 'overlap', 'helicity', 'compression_Q',
              'material_turn', 'metric_pressure', 'circulation', 'mixed', 'interference', 'near')
TARGETS = ('net_Z', 'net_Q', 'pressure', 'middle_P')
# Exclude direct accounting identities from the candidate menu.
EXCLUDE = {('near', 'pressure'), ('near', 'net_Q'), ('mixed', 'net_Q')}


def channels(rows):
    out = []
    for r in rows:
        j = r['joint']
        gram = np.asarray(j['gram'])
        out.append(dict(metric_pressure=float(np.trace(j['geometry']['C_pressure'])),
                        circulation=float(np.linalg.norm(j['geometry']['W'])), middle_Y=j['principal']['middle_Y'], turning=r['turning'],
                        overlap=j['overlap'], helicity=j['helicity'],
                        compression_Q=j['principal']['Q'][0], material_turn=j['material']['turning'],
                        mixed=j['work'][2], interference=float(gram.sum()-gram.trace()),
                        near=sum(j['work'][:3]), net_Z=r['P']-r['D'], net_Q=j['Qdot_half'],
                        pressure=j['total_work']-j['work'][2], middle_P=j['principal']['P'][1]))
    return {k:np.asarray([x[k] for x in out], dtype=float) for k in out[0]}


def propose(data):
    """Fit delta y(t+lag) = slope * delta x(t) + intercept on the first 60%."""
    n = len(data['net_Z'])
    split = int((n-1)*.6)
    if split < 3 or n-1-split < 2:
        return [], 0
    candidates = []
    for x in PREDICTORS:
        for y in TARGETS:
            if (x,y) in EXCLUDE:
                continue
            for lag in (0,1):
                u = np.diff(data[x])[:split-lag]
                v = np.diff(data[y])[lag:split]
                if len(u) < 3 or not np.isfinite(u).all() or not np.isfinite(v).all():
                    continue
                a, b = u-u.mean(), v-v.mean()
                if min(np.linalg.norm(a), np.linalg.norm(b)) < 1e-10:
                    continue
                slope = float(a@b/(a@a))
                r = float(a@b/(np.linalg.norm(a)*np.linalg.norm(b)))
                candidates.append(dict(x=x, y=y, lag=lag, split=split, train_r=r, slope=slope,
                                       intercept=float(v.mean()-slope*u.mean())))
    candidates.sort(key=lambda c:-abs(c['train_r']))
    return candidates[:3], len(candidates)


def summary(receipt):
    rows = receipt['rows']
    t = np.array([r['t'] for r in rows])
    data = [r['joint'] for r in rows]
    def area(values):
        return np.trapezoid(np.asarray(values), t, axis=0)
    matrix = area([d['principal']['work'] for d in data])
    loss = float(area([d['loss'] for d in data]))
    projection = float(area([d['projection_work'] for d in data]))
    change = .5*(data[-1]['Q']-data[0]['Q'])
    defect = change+loss-matrix.sum()-projection
    terminal = three_time(rows)
    flags = []
    volume = max(d['material']['volume_error'] for d in data)
    if volume > .001:
        flags.append('MATERIAL_VOLUME')
    if abs(defect) > .001*max(1., data[0]['Q'], data[-1]['Q']):
        flags.append('Q_QUADRATURE')
    if terminal.get('max_test_norm', 1) > 1.001 or abs(terminal.get('residual', 0)) > .001:
        flags.append('ADJOINT_RESOLUTION')
    return dict(nodes=len(t), warnings=flags, padded_grid=data[0]['grid'], signed_matrix=matrix.tolist(),
                source_by_axis=matrix.sum(axis=1).tolist(), Q_start=data[0]['Q'], Q_end=data[-1]['Q'],
                loss=loss, projection=projection, Q_quadrature_residual=float(defect),
                max_projection_rms=max(d['projection_rms'] for d in data),
                worst_volume_error=volume,
                max_pooled_fraction=max(d['principal']['pooled_fraction'] for d in data),
                overlap=float(area([d['overlap'] for d in data])),
                three_time=terminal, proof=False)
