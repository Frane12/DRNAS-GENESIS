"""Cross-check matched upstream artifacts and separate the growth and the pre-existing gap."""
import argparse
import csv
import io
import json
from pathlib import Path
import zipfile
import numpy as np


def data(root, kind, panel):
    with zipfile.ZipFile(root/f'{kind}-{panel}.zip') as z:
        assert z.testzip() is None
        return (json.loads(z.read('result/packets.json')),np.genfromtxt(io.BytesIO(z.read('result/energy_trace.csv')),delimiter=',',names=True),json.loads(z.read('result/summary.json')))


def interval(t,y,a,b):
    times=np.r_[a,t[(t>a)&(t<b)],b]
    values=np.interp(times,t,y)
    return float(np.trapezoid(values,times))


def joined(root,panel):
    rec,fine,summ=data(root,'record',panel)
    breath,f2,_=data(root,'breathing',panel)
    packs,f3,_=data(root,'packets',panel)
    for f in (f2,f3):
        for name in ('t','E','Z','Q'):
            assert np.allclose(fine[name],f[name],rtol=1.e-10,atol=1.e-10)
    nu=summ['nu']
    t=fine['t']
    z=fine['Z']/2  # energy_trace.Z is ||omega||^2; packets.json uses half.
    b=t[-1]
    peaks=np.flatnonzero((z[1:-1]>=z[:-2])&(z[1:-1]>z[2:]))+1
    troughs=np.flatnonzero((z[1:-1]<=z[:-2])&(z[1:-1]<z[2:]))+1
    assert len(peaks)==len(troughs)==1 and peaks[0]<troughs[0]
    h,m=peaks[0],troughs[0]
    H=z[h]; a=t[m]
    crosses=np.flatnonzero(z[m:]>=H)
    tc=t[m+crosses[0]] if len(crosses) else None
    coarse=np.array([r['t'] for r in rec])
    means=[]
    for r,o,p in zip(rec,breath,packs,strict=True):
        assert r['t']==o['t']==p['t'] and np.isclose(r['Z'],o['Z'])
        assert np.isclose(r['Z'],np.interp(r['t'],t,z))
        assert np.allclose(r['T'],p['T']) and np.allclose(r['E'],p['E'])
        w=np.array(r['W']).sum(axis=0)/(2*r['Z'])
        assert np.allclose(w,o['band_means'],rtol=1e-8,atol=1e-8)
        means.append(w)
    means=np.asarray(means).T
    # The dyadic cutoff K stays at 2 over all compared recovery intervals.
    k=2**np.floor(np.log2(2*(z[m:]/z[0])**(1/3)))
    assert np.all(k==2)
    bands=[2*interval(coarse,mu,a,b) for mu in means]
    damp=interval(t,nu*fine['Q']/z,a,b)
    gain=np.log(z[-1]/z[m])
    debt=np.log(H/z[m])
    ts=np.unique(np.r_[a,t[m:]])
    high=np.interp(ts,coarse,2*means[2:].sum(axis=0))-np.interp(ts,t,nu*fine['Q']/z)
    high_prefix=np.r_[0,np.cumsum(.5*(high[1:]+high[:-1])*np.diff(ts))]
    obs=dict(initial_energy=float(fine['E'][0]),final_energy=float(fine['E'][-1]),final_time=float(b),
             peak_time=t[h],low_time=a,crossing_grid=tc,first_peak=H,low_Z=z[m],final_Z=z[-1],
             final_over_record=z[-1]/H,refilled_drop=(z[-1]-z[m])/(H-z[m]),
             deficit_log=debt,observed_log_gain=gain,observed_log_record_gain=max(0.,gain-debt),
             fine_tail_at_cross=None if tc is None else float(fine['Qtail'][m+crosses[0]]),
             fine_tail_at_end=fine['Qtail'][-1],quad_band_log_works=bands,quad_viscous_log_loss=damp,
             quad_error=sum(bands)-damp-gain,high_max_rate=float(high.max()),
             high_max_prefix=float(high_prefix.max()),high_excess=max(0.,float(high_prefix.max())-debt))
    file=root/f'spatial-{panel}.zip'
    if file.exists():
        sp,fs,_=data(root,'spatial',panel)
        assert np.allclose(fs['Z'],fine['Z'])
        regions={}
        for tt in (1.25,1.30,1.5):
            row=min(sp,key=lambda r:abs(r['t']-tt)); reg=row['regions']['0.01']
            assert abs(row['t']-tt)<1e-10
            regions[str(tt)]=dict(energy_fraction=reg['energy']/row['E'], enstrophy_fraction=reg['enstrophy']/row['Z'],
                                  instantaneous_fixed_region_energy_rate=reg['energy_rate_fixed_region'])
        obs['top_vorticity_one_percent']=regions
    return obs


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archives',type=Path);parser.add_argument('output',type=Path)
    args=parser.parse_args()
    res={p.stem.removeprefix('record-'):joined(args.archives,p.stem.removeprefix('record-')) for p in sorted(args.archives.glob('record-*.zip'))}
    args.output.write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
