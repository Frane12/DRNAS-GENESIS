"""DRNAS QM-01: numerical double-slit teaching model, not an NHC certificate."""
import argparse
import json
from pathlib import Path
import numpy as np

H = 6.62607015e-34
M = 9.1093837139e-31
E = 1.602176634e-19


def simulate(voltage=150.0, separation=1e-6, width=2e-7, distance=1.0,
             n=5000, seed=20261130):
    if not (np.isfinite([voltage, separation, width, distance]).all()
            and 1 <= voltage <= 1000 and 0 < width < separation and distance > 0
            and isinstance(n, int) and 100 <= n <= 200000):
        raise ValueError('Invalid geometry or nonrelativistic model parameters')
    wavelength = H / np.sqrt(2*M*E*voltage)
    if distance < 20*(separation+width)**2/wavelength or 6*wavelength/separation > 0.05:
        raise ValueError('Far-field/paraxial approximation not sufficiently justified')
    spacing = wavelength*distance/separation
    x = np.linspace(-6, 6, 6001)
    envelope = np.sinc(width/separation*x)
    a = envelope*np.exp(1j*np.pi*x)/np.sqrt(2)
    b = envelope*np.exp(-1j*np.pi*x)/np.sqrt(2)
    coherent = abs(a+b)**2
    tagged = abs(a)**2+abs(b)**2
    classical = np.exp(-0.5*((x-2)/0.38)**2)+np.exp(-0.5*((x+2)/0.38)**2)
    raw = np.stack((classical, coherent, tagged))
    probabilities = raw/raw.sum(axis=1, keepdims=True)
    rng = np.random.default_rng(seed)
    hits = np.stack([rng.choice(x, size=n, p=p) for p in probabilities])
    ref = envelope**2*(1+np.cos(2*np.pi*x))
    half = np.argmin(abs(x-0.5)); center = len(x)//2
    checks = {
        'finite_nonnegative': bool(np.isfinite(probabilities).all() and (probabilities >= 0).all()),
        'normalized': bool(np.max(abs(probabilities.sum(axis=1)-1)) < 1e-12),
        'independent_cosine_identity': bool(np.max(abs(coherent-ref)) < 1e-12),
        'symmetric': bool(np.max(abs(probabilities-probabilities[:, ::-1])) < 1e-12),
        'destructive_interference': bool(coherent[half] < 1e-12*coherent[center]),
        'which_path_fills_minimum': bool(tagged[half] > 0 and
                                        abs(tagged[half]-envelope[half]**2) < 1e-12),
        'single_hit_per_trial': bool(hits.shape == (3, n)),
        'phase_shift_swaps_fringe': bool(abs(a[center]-b[center])**2 < 1e-12
                                         and abs(abs(a[half]-b[half])**2-2*envelope[half]**2) < 1e-12
                                         and abs(a[half]-b[half])**2 > 0),
    }
    result = {'module': 'QM01_DOUBLE_SLIT', 'verdict': 'RESEARCH_ONLY',
              'physical_validation': False, 'verified_claims': [],
              'scope': 'Ideal coherent equal slits, far-field, conditional screen probabilities; classical analogy has independent scaled geometry.',
              'voltage_V': voltage, 'slit_separation_m': separation, 'slit_width_m': width,
              'screen_distance_m': distance, 'wavelength_m': float(wavelength),
              'fringe_spacing_m': float(spacing), 'hits_per_case': n, 'seed': seed,
              'checks': checks, 'all_local_checks_pass': all(checks.values())}
    return result, x, probabilities, hits


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=Path('.'))
    p.add_argument('--voltage', type=float, default=150)
    p.add_argument('--separation', type=float, default=1e-6)
    p.add_argument('--width', type=float, default=2e-7)
    p.add_argument('--distance', type=float, default=1)
    p.add_argument('--hits', type=int, default=5000)
    p.add_argument('--seed', type=int, default=20261130)
    args = p.parse_args()
    r, x, prob, hits = simulate(args.voltage, args.separation, args.width,
                               args.distance, args.hits, args.seed)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out/'qm01_result.json').write_text(json.dumps(r, indent=2)+'\n')
    np.savetxt(args.out/'qm01_distribution.csv', np.column_stack((x, prob.T)),
               delimiter=',', header='screen_fringe_units,paintball,coherent,which_path', comments='')
    np.savetxt(args.out/'qm01_hits.csv', hits.T, delimiter=',',
               header='paintball,coherent,which_path', comments='')
    print(json.dumps(r))
    return 0 if r['all_local_checks_pass'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
