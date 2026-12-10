"""Report genuine peak-trough-peak cycles, pressure coefficients, and paired perturbations."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np


def read(path):
    with path.open() as stream:
        return [{k:(v if k=='case' else float(v)) for k,v in row.items()} for row in csv.DictReader(stream)]


def summarize(root):
    out={}
    for path in sorted(root.glob('cycle*.csv')):
        nu=float('.'+path.stem.split('-')[-1])
        rows=read(path)
        v=np.asarray([r['W']-nu*r['Q'] for r in rows])
        t=np.asarray([r['t'] for r in rows]);z=np.asarray([r['Z'] for r in rows])
        turns=np.flatnonzero((v[:-1]>0)!=(v[1:]>0))
        assert len(turns)==3 and len(rows)>turns[-1]+1
        h,m,p=turns
        first=max(z[h:h+2]); second=max(z[p:p+2]);low=min(z[m:m+2])
        hits=np.flatnonzero(z[m+1:]>=first)
        trough_index=m+int(z[m+1]<z[m])
        second_index=p+int(z[p+1]>z[p])
        renewal=slice(trough_index,second_index+1)
        stretch=np.asarray([r['W'] for r in rows])/z
        viscous=nu*np.asarray([r['Q'] for r in rows])/z
        work=float(np.trapezoid(stretch[renewal],t[renewal]))
        loss=float(np.trapezoid(viscous[renewal],t[renewal]))
        peak_row=rows[p+int(z[p+1]>z[p])]
        out[path.stem]=dict(first_peak_bracket=list(t[h:h+2]),trough_bracket=list(t[m:m+2]),
             second_peak_bracket=list(t[p:p+2]),second_over_first=float(second/first),low_over_first=float(low/first),
             gap_recovered=(second-low)/(first-low),first_cross_after_trough=float(t[m+1+hits[0]]) if len(hits) else None,
             Qtail_second_peak=peak_row['Qtail'],log_gap_before_renewal=float(np.log(first/low)),
             log_stretch_work=work,log_viscous_loss=loss,
             log_budget_quadrature_error=work-loss-float(np.log(second/low)))
        if path.stem.startswith('cycle128-'):
            archives=json.loads((root/'upstream.json').read_text())
            archive=archives[f'n128-nu{nu:.2f}-reference']
            energy0=archive['initial_energy']
            dissipated=np.r_[0.,nu*np.cumsum((z[:-1]+z[1:])*np.diff(t))]
            energy=energy0-dissipated
            check=float(np.interp(archive['final_time'],t,energy))
            assert abs(check-archive['final_energy'])/energy0<1.e-6
            first_index=h+int(z[h+1]>z[h])
            out[path.stem].update(first_energy_over_initial=float(energy[first_index]/energy0),
                                  second_energy_over_initial=float(energy[second_index]/energy0),
                                  energy_reconstruction_relative_error_at_1_50=abs(check-archive['final_energy'])/energy0)
    for path in sorted(root.glob('intervention*.csv')):
        rows=read(path)
        if '.probe.' in path.name:
            nu=float('.'+path.stem.split('-')[-1].split('.')[0])
            rates=[]
            for r in rows:
                cap=np.sqrt(r['D2']*r['Qh']/2)
                rates.append({**{k:r[k] for k in ('t','high_rate','cap_rate','aligned_cap_rate','C_required','F','P_over_B','alignment','cutoff')},
                              'critical_alignment':float(nu*r['Q']/cap) if cap else None})
            if rates and rates[0]['t']==0:
                # The reference's exact Fourier support is |k| <= sqrt(2). FFT leakage
                # makes apparent angles and thresholds meaningless at the initial t.
                rates[0]['alignment']=None
                rates[0]['critical_alignment']=None
            out[path.stem]=rates
            continue
        result={}
        for case in ('unchanged','flip_2_to_4','flip_4_to_8'):
            group=[r for r in rows if r['case']==case]
            assert group and abs(group[-1]['t']-1.5)<1.e-10
            a,b=group[0],group[-1];H=a['historical_Z']
            nu=float('.'+path.stem.split('-')[-1])
            crossings=[r['t'] for r in group if r['Z']>=H]
            result[case]=dict(restart=a['t'],Z_start_over_H=a['Z']/H,instant_log_Z_rate=(a['W']-nu*a['Q'])/a['Z'],
                          crossed=crossings[0] if crossings else None,endpoint_over_H=b['Z']/H,
                          min_over_H=min(r['Z'] for r in group)/H,Qtail_crossing=next((r['Qtail'] for r in group if r['Z']>=H),None),
                          Qtail_end=b['Qtail'])
        out[path.stem]=result
    return out


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('results',type=Path)
    p=parser.parse_args().results
    (p/'measured.json').write_text(json.dumps(summarize(p),indent=2,allow_nan=False)+'\n')
