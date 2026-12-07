"""Check the four saved time series, their initial calibration and integral balances."""
import json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from core_turn import A, B, NU, STRAIN, AMPLITUDE

ROOT = Path(__file__).resolve().parent
CASES = {'64': (3., .05), '96': (3., .05), '64_dt_half': (1.6, .05), '96_turn': (.45, .005)}


def analyse(case):
    data = np.genfromtxt(ROOT / f'radius_{case}.csv', delimiter=',', names=True)
    t, peak, net = data['t'], data['peak'], data['net']
    end, sample = CASES[case]
    assert np.allclose(t, np.arange(round(end/sample)+1)*sample)
    for key in data.dtype.names:
        assert np.isfinite(data[key]).all(), key
    assert np.max(abs(data['box_max']-peak))<1e-8
    assert np.max(data['div_max_mode'])<1e-12
    assert np.all(data['reentry_rays50']==0) and np.all(data['reentry_rays80']==0)
    assert abs(peak[0]-2*AMPLITUDE)<1e-7
    assert abs(data['stretch'][0]/peak[0]-STRAIN)<1e-7
    assert abs(data['viscous'][0]/peak[0]+NU*(1+4/A**2+1/B**2))<1e-6
    events=np.flatnonzero(np.diff(np.sign(net)))
    assert len(events)==1 and net[0]>0 and net[-1]<0
    i=int(events[0])
    weights=[-net[i+1]/(net[i]-net[i+1]), net[i]/(net[i]-net[i+1])]
    crossing={key:float(np.dot(weights,data[key][i:i+2]))
              for key in ('t','r50','h50','r80','peak','circ50','stretch','viscous','r_min_cells50')}
    j=int(np.argmin(data['r50']))
    assert np.all(np.diff(data['r50'][:i+2])<0)
    assert np.all(np.diff(peak[i+1:])<0) and np.all(np.diff(data['circ50'][i+1:])<0)
    residual_peak=abs(peak[-1]-peak[0]-simpson(net,x=t))/peak[0]
    energy=data['energy_mean']
    residual_energy=abs(energy[-1]-energy[0]+NU*simpson(data['omega2_mean'],x=t))/energy[0]
    assert residual_peak<3e-4 and residual_energy<1e-5
    return dict(bracket=list(t[i:i+2]), crossing=crossing,
                min_sampled_radius=float(data['r50'][j]), time_of_sampled_min=float(t[j]),
                peak_relative_balance_error=residual_peak, energy_relative_balance_error=residual_energy)


if __name__ == '__main__':
    result={key:analyse(key) for key in CASES}
    print(json.dumps(result,indent=2))
