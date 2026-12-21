"""CAPTURE RN-CORE01. Passive signed spatial source, unforced 3D periodic.
No solver state is modified. See RN_CORE.md for the two local densities.
"""
import math
import numpy as np

CUTS = (50, 70, 90)
PARTS = ('variance', 'pressure_iso', 'pressure_dev', 'viscous', 'normalization')
EXTRA = ('signed', 'positive', 'negative', 'omega_form', 'volume', 'z_share',
         'material', 'flux_out', 'grid_residual', 'storage_rate')


def contraction(x, y):
    return np.einsum('ij...,ij...->...', x, y)


class Observer:
    """One instance per trajectory. Only one past scalar field and a byte mask persist."""
    def __init__(self):
        self.last = None

    def __call__(self, row, *args):
        self.last = fields(row, *args, self.last)


def flux_divergence(u, b, k):
    # Full collocation flux. Set the derivative of the real Nyquist mode
    # to zero. Aliasing/product-rule effects stay in grid_residual.
    out = 0.
    for j in range(3):
        q = k[j]
        deriv = np.where(abs(q) == b.shape[j]/2, 0., q)
        out = out + (1j*deriv)*np.fft.fftn(u[j]*b)
    return np.fft.ifftn(out).real


def fields(row, S, Hminus, lapS, w, sw, lapw, fluct, nu, u, wd, sd, k, last):
    """Hminus is minus Hess(p) on the solver band. All means use the full box."""
    z, p, D = row['Z'], row['P'], row['D']
    need(z > 0, "RN requires positive Z")
    a, d = p/z, D/z
    den = z**1.5
    # S is symmetric and trace-free up to roundoff.
    g = np.einsum('il...,lj...->ij...', S, S)
    s2 = contraction(S, S)
    for i in range(3):
        g[i, i] -= 0.5*s2
    g += 0.75*a*S
    iso = -4/3 * np.trace(g) * np.trace(Hminus)
    parts = dict(variance=np.einsum('i...,i...->...', fluct, fluct),
                 pressure_iso=iso, pressure_dev=-4*contraction(g, Hminus)-iso,
                 viscous=-4*nu*contraction(g, lapS),
                 normalization=-2*d*contraction(g, S))
    signed = sum(parts.values())
    # Independent vorticity formula. Its difference from the cofactor
    # formula need not vanish in a subregion. Do not equate the two locally.
    stress = (np.einsum('i...,ij...,j...->...', w, Hminus, w)
              + 2*nu*np.einsum('i...,i...->...', lapw, sw)
              + nu*np.einsum('i...,ij...,j...->...', w, lapS, w))
    omega = parts['variance'] + stress - 3*a*nu*contraction(S, lapS)
    w2 = np.einsum('i...,i...->...', w, w)
    production = np.einsum('i...,i...->...', w, sw)
    b = production/den
    local_Pdot = (2*np.einsum('i...,i...->...', wd, sw)
                  + np.einsum('i...,ij...,j...->...', w, sd, w))
    storage_rate = local_Pdot - 1.5*(a-d)*production
    material = np.einsum('i...,i...->...',sw,sw) + stress - 1.5*(a-d)*production
    flux_out = den*flux_divergence(u, b, k)
    grid_residual = storage_rate - material + flux_out
    parts.update(signed=signed, positive=np.maximum(signed, 0.),
                 negative=np.maximum(-signed, 0.), omega_form=omega,
                 material=material, material_abs=np.abs(material),
                 balance_abs=np.abs(material+0.5*a*a*w2), flux_out=flux_out,
                 grid_residual=grid_residual, storage_rate=storage_rate)
    labels = np.zeros_like(w2, dtype=np.uint8)
    motion = {}
    peak2 = float(np.max(w2))
    if peak2 <= 0:
        raise ValueError('RN requires nonzero vorticity')
    for cut in (0, *CUTS):
        mask = True if not cut else w2 >= peak2*(cut/100)**2
        tag = 'rn%d_' % cut
        if cut:
            labels[mask] = cut
        if not cut or last is None:
            motion[cut] = 0.
        else:
            old_b, old_labels, old_motion = last
            delta = mask.astype(np.int8) - (old_labels >= cut)
            motion[cut] = old_motion[cut] + float(np.mean(delta*(b+old_b)))/2
        row[tag+'motion'] = motion[cut]
        row[tag+'storage'] = float(b.sum(where=mask)/w2.size)
        for key, x in parts.items():
            row[tag+key] = float(x.sum(where=mask)/(w2.size*den))
        row[tag+'volume'] = float(np.mean(mask))
        row[tag+'z_share'] = float(w2.sum(where=mask)/(2*z*w2.size))
    # No correction is silently assigned to core or complement.
    row['rn_rhs'] = (row['Pdot'] + 1.5*a*D - 0.5*a*p)/den
    row['rn_defect'] = row['rn_rhs'] - row['rn0_signed']
    return b, labels, motion


def need(condition, reason):
    if not condition:
        raise ValueError('RN-CORE01: '+reason)


def _sample(r):
    z, p, D = r['Z'], r['P'], r['D']
    need(z > 0 and D >= 0 and r['E'] > 0, 'invalid physics')
    prev = 1.0
    for cut in (0, *CUTS):
        tag = 'rn%d_' % cut
        signed = r[tag+'signed']
        pos, neg = r[tag+'positive'], r[tag+'negative']
        scale = 1 + sum(abs(r[tag+k]) for k in PARTS)
        need(abs(signed - sum(r[tag+k] for k in PARTS)) < 1e-10*scale,
             'signed source mismatch')
        need(min(pos, neg) >= 0 and abs(signed-pos+neg) < 1e-10*scale,
             'wrong positive or negative part')
        volume = r[tag+'volume']
        need(0 <= volume <= prev and 0 <= r[tag+'z_share'] <= 1+1e-10, 'invalid mask')
        prev = volume
    need(abs(r['rn0_z_share']-1) < 1e-10 and r['rn0_volume'] == 1, 'domain normalization')
    a = p/z
    rhs = (r['Pdot'] + 1.5*a*D - 0.5*a*p)/z**1.5
    scale = 1 + abs(rhs) + abs(r['rn0_signed'])
    need(abs(r['rn_rhs']-rhs)+abs(rhs-r['rn0_signed']-r['rn_defect']) < 1e-10*scale,
         'Galerkin closure mismatch')
    need(abs(r['rn0_storage']-p/z**1.5) <= 1e-10*(1+abs(p/z**1.5)), 'B normalization')
    need(abs(r['rn0_flux_out']) < 1e-8*(1+abs(rhs)) and r['rn0_motion'] == 0,
         'whole-box transport')
    need(abs(r['rn0_storage_rate']+a*a/math.sqrt(z)-rhs) < 1e-9*scale, 'B rate')
    terms = {k:v for k,v in r.items() if k.startswith('rn')}
    for cut in (0,*CUTS):
        tag = 'rn%d_' % cut
        for key in (*PARTS,*EXTRA,'storage','motion'):
            need(tag+key in r, 'truncated local terms')
        closure = r[tag+'storage_rate']-r[tag+'material']+r[tag+'flux_out']-r[tag+'grid_residual']
        need(abs(closure) <= 1e-10*(scale+sum(abs(r[tag+k]) for k in EXTRA)), 'local closure')
    terms.update(clock=z, square=a*a/math.sqrt(z), defect_abs=abs(r['rn_defect']))
    need(all(math.isfinite(x) for x in (*terms.values(),r['t'],p,D,r['E'])), 'nonfinite')
    return terms


def audit(rows, warnings, nu):
    """First upward doublings, log-linear Z crossing, linear rates in physical time."""
    need(len(rows) >= 2 and len(warnings) == len(rows) and rows[0]['t'] == 0
         and nu > 0 and math.isfinite(nu), 'missing samples or metadata')
    z0 = rows[0]['Z']
    rates = [_sample(r) for r in rows]
    b0 = rows[0]['P']/z0**1.5
    endpoints = {k for k in rates[0] if k.endswith(('_storage','_motion'))}
    total = {k:v if k in endpoints else 0. for k,v in rates[0].items()}
    previous = total.copy()
    records = []
    last_rho = None
    target = 2*z0
    left = 0.
    warned = False
    flags = set()
    for i, (x, y) in enumerate(zip(rows, rows[1:])):
        dt = y['t']-x['t']
        need(dt > 0 and rates[i].keys() == total.keys() == rates[i+1].keys(), 'broken trajectory')
        warned |= bool(warnings[i] or warnings[i+1])
        def prefix(f):
            return {k:(rates[i][k]+f*(rates[i+1][k]-rates[i][k]) if k in endpoints
                       else v+dt*f*(rates[i][k]+0.5*f*(rates[i+1][k]-rates[i][k])))
                    for k,v in total.items()}
        while x['Z'] < target <= y['Z']:
            n = len(records)+1
            f = math.log(target/x['Z'])/math.log(y['Z']/x['Z'])
            t = x['t']+dt*f
            u = prefix(f)
            p = (1-f)*x['P']+f*y['P']
            e = (1-f)*x['E']+f*y['E']
            R = b0+u['rn_rhs']
            scalar = p/target**1.5+u['square']
            rho = R/((n+1)*math.sqrt(target))
            clock = u['clock']-previous['clock']
            lower = 16*(1-2**(-0.25))**2*math.sqrt(target)/R if R > 0 else None
            tol = 1e-3*max(abs(R),abs(scalar),1e-14)
            marks = []
            if warned:
                marks.append('SCALE_WARNING')
            if abs(R-scalar) > tol:
                marks.append('TIME_WARNING')
            if u['defect_abs'] > 0.01*max(abs(R),1e-14):
                marks.append('PROJECTION_WARNING')
            if lower is None or clock < lower:
                marks.append('CLOCK_WARNING')
            if abs(rows[0]['E']-e-2*nu*u['clock']) > 1e-3*rows[0]['E']:
                marks.append('ENERGY_WARNING')
            if last_rho is not None and rho > last_rho:
                marks.append('RHO_RISE')
            by_cut = {}
            for cut in CUTS:
                tag = 'rn%d_' % cut
                regions = {}
                for name in ('core','outside'):
                    def value(v,k):
                        return v[tag+k] if name=='core' else v['rn0_'+k]-v[tag+k]
                    cumul = {k:value(u,k) for k in (*PARTS,*EXTRA)}
                    local = {k:v-value(previous,k) for k,v in cumul.items()}
                    for key in ('storage','motion'):
                        local[key+'_delta'] = value(u,key)-value(previous,key)
                    local['exchange'] = local['motion_delta']-local['flux_out']
                    local['time_residual'] = (local['storage_delta']-local['motion_delta']
                                              -local['storage_rate'])
                    pos, neg = local['positive'],local['negative']
                    local['cancellation'] = 1-abs(local['signed'])/(pos+neg) if pos+neg > 0 else None
                    local['mean_volume'] = local.pop('volume')/(t-left)
                    local['mean_z_share'] = local.pop('z_share')/(t-left)
                    local['prefix_signed'] = cumul['signed']
                    local['prefix_omega_form'] = cumul['omega_form']
                    regions[name] = local
                if abs(regions['core']['exchange']+regions['outside']['exchange']) > 1e-8*(1+abs(R)):
                    raise ValueError('RN-CORE01: unmatched transport')
                gap = b0+sum(h['prefix_signed'] for h in regions.values())+u['rn_defect']-R
                need(abs(gap) <= 1e-9*(1+abs(R)+u['defect_abs']), 'record closure')
                core = regions['core']
                if abs(core['time_residual']) > 0.01*max(core['positive']+core['negative'], abs(core['storage_delta']),1e-14):
                    marks.append('MASK_'+str(cut)+'_WARNING')
                if abs(core['grid_residual']) > 0.01*max(core['positive']+core['negative'],1e-14):
                    marks.append('LOCAL_GRID_'+str(cut)+'_WARNING')
                if core['signed']*core['omega_form'] < 0:
                    marks.append('LOCAL_SIGN_DISAGREEMENT_'+str(cut))
                if core['signed'] > 0 and regions['outside']['signed'] < 0:
                    marks.append('CORE_DRIVE_'+str(cut))
                by_cut[str(cut)] = regions
            if min(v['core']['signed'] for v in by_cut.values()) < 0 < max(
                    v['core']['signed'] for v in by_cut.values()):
                marks.append('MASK_SENSITIVE')
            records.append(dict(n=n,t_start=left,t=t,t_lo=x['t'],t_hi=y['t'],Z=target,
                                R=R,R_scalar=scalar,rho=rho,R_gap=R-scalar,
                                clock=clock,clock_lower=lower,projection=u['rn_defect'],
                                projection_abs=u['defect_abs'],flags=marks,regions=by_cut))
            flags.update(marks)
            left,previous,last_rho = t,u,rho
            target *= 2
        total = prefix(1.)
    if warned:
        flags.add('SCALE_WARNING')
    return dict(schema='RN-CORE01',scope='SAMPLED_PERIODIC',proof_memory=False,
                universal_bound='UNKNOWN',cuts=list(CUTS),initial_B=b0,
                max_rho_sampled=max((r['rho'] for r in records),default=None),
                clock_lower_sum=sum(r['clock_lower'] for r in records)
                    if all(r['clock_lower'] is not None for r in records) else None,
                energy_clock_budget=rows[0]['E']/(2*nu),
                status='REFINE' if any(k.endswith('_WARNING') for k in flags) else 'SAMPLED_ONLY',
                flags=sorted(flags),records=records,partial_next=dict(
                    target=target,t_start=left,t_stop=rows[-1]['t'],
                    increment=total['rn_rhs']-previous['rn_rhs'],
                    core_increments={str(c):total[f'rn{c}_signed']-previous[f'rn{c}_signed'] for c in CUTS}))


def replay(path, rows, nu):
    import json
    if not any(k.startswith('rn') for r in rows for k in r):
        return None  # Older runs do not have the local products.
    with (path/'scale_stream.jsonl').open() as f:
        scales = [json.loads(line) for line in f]
    need(len(scales) == len(rows) and all(abs(s['t']-r['t']) < 1e-12
         and type(s['warning']) is bool for r,s in zip(rows,scales)), 'scale stream mismatch')
    return audit(rows, [s['warning'] for s in scales], nu)
