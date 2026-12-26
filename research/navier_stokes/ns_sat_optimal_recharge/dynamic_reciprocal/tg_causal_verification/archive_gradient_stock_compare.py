"""Reproducible detailed N224 matched full-field stock/centroid decomposition.
Input exact GitHub artifacts 17788198789 and 17790255885 (read-only).
"""
from pathlib import Path
import argparse, csv, hashlib, json, zipfile
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def load(p):
    with zipfile.ZipFile(p) as z:return json.loads(z.read('summary.json'))
def expand(r):
    # For 3D tracefree S: ||(S²)^0||² = (tr S²)^2/6 = 2/3*(tr S²)^2/4.
    A2=2/3*r['strain_fourth'];K2=2*r['Qp'];B2=2*r['F0'];cross=(B2-A2-K2)/2
    GA=r['gradient_A0_norm2'];GK=r['gradient_K0_norm2'];GC=r['gradient_K0_A0_cross'];GB=r['gradient_B0_norm2']
    assert abs(GB-(GA+GK+2*GC))<1e-8*GB
    return dict(t=r['t'],Z=r['Z'],H=r['native_row']['H'],F0=r['F0'],
      gram_anisotropic_norm2=r['gram_anisotropic_norm2'],gram_left_deviatoric=r['gram_left_deviatoric'],gram_misalignment=r['gram_misalignment'],
      A0_norm2=A2,K0_norm2=K2,B0_norm2=B2,storage_cross=cross,
      gradient_A0_norm2=GA,gradient_K0_norm2=GK,gradient_B0_norm2=GB,gradient_cross=GC,
      centroid_A0=GA/A2,centroid_K0=GK/K2,centroid_B0=GB/B2,
      gradient_cross_cosine=GC/(GA*GK)**.5,
      mixed_visc_pair=r['mixed_visc_pair'],remaining_visc_after_quarter=r['remaining_visc_after_quarter'])
def main():
    p=argparse.ArgumentParser();p.add_argument('primary');p.add_argument('half');p.add_argument('--out',default='.')
    a=p.parse_args();out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
    raw=[load(a.primary),load(a.half)];lanes=[[expand(r) for r in x] for x in raw]
    assert len(lanes[0])==len(lanes[1])==9
    for x,y in zip(*lanes):assert abs(x['t']-y['t'])<1e-14
    keys=list(lanes[0][0]); rel={k:max(abs(x[k]-y[k])/max(1e-300,abs(x[k])) for x,y in zip(*lanes)) for k in keys}
    summary={}
    for lane,rs in zip(('primary','half'),lanes):
        first,last=rs[0],rs[-1];delta=last['gradient_B0_norm2']-first['gradient_B0_norm2']
        db={k:factor*(last[k]-first[k]) for k,factor in [('gradient_A0_norm2',1),('gradient_K0_norm2',1),('gradient_cross',2)]}
        assert abs(sum(db.values())-delta)<1e-8*delta
        summary[lane]=dict(endpoint_ratios={k:last[k]/first[k] for k in keys if first[k]!=0},gradient_growth_delta=delta,
                          gradient_growth_components=db,gradient_growth_signed_fractions={k:v/delta for k,v in db.items()})
    comparison=dict(artifact_ids=[17788198789,17790255885],artifact_zip_sha256=[sha(a.primary),sha(a.half)],
       description='full matched N224 saved-field stock decomposition, no rate/source causality inferred',
       primary=lanes[0],half=lanes[1],max_relative_difference=rel,endpoint_summary=summary)
    (out/'N224-detailed-gradient-stock.json').write_text(json.dumps(comparison,indent=2))
    with open(out/'N224-detailed-gradient-stock.csv','w') as f:
        w=csv.writer(f);w.writerow(['lane',*keys])
        for name,rs in zip(('primary','half'),lanes):
            for row in rs:w.writerow([name,*[row[k] for k in keys]])
    fig,ax=plt.subplots(2,2,figsize=(11,8),sharex=True)
    for name,rs,style in zip(('primary','half'),lanes,('-','--')):
        t=[r['t'] for r in rs];f=rs[0]
        for k,label in [('gradient_A0_norm2','strain-square'),('gradient_K0_norm2','pressure'),('gradient_B0_norm2','joint')]:
            ax[0,0].plot(t,[r[k]/f[k] for r in rs],style,label=f'{name} {label}')
        for k,label in [('centroid_A0','strain-square'),('centroid_K0','pressure'),('centroid_B0','joint')]:
            ax[0,1].plot(t,[r[k] for r in rs],style,label=f'{name} {label}')
        delta=summary[name]['gradient_growth_delta']
        for k,label,factor in [('gradient_A0_norm2','strain-square',1),('gradient_K0_norm2','pressure',1),('gradient_cross','cross',2)]:
            ax[1,0].plot(t,[factor*(r[k]-f[k])/delta for r in rs],style,label=f'{name} {label}')
        ax[1,1].plot(t,[r['gradient_cross_cosine'] for r in rs],style,label=name)
    ax[0,0].set_ylabel('gradient squared / initial');ax[0,1].set_ylabel('spectral centroid |k|²')
    ax[1,0].set_ylabel('signed change / final joint change');ax[1,1].set_ylabel('gradient cross cosine')
    for a0 in ax.flat:a0.grid(alpha=.2);a0.legend(fontsize=7)
    for a0 in ax[1,:]:a0.set_xlabel('Actual saved time')
    fig.suptitle('N224 paired full fields: stock and geometry (not differential source attribution)')
    fig.tight_layout();fig.savefig(out/'N224-detailed-gradient-stock.png',dpi=150)
    print(json.dumps({'max_relative_difference':rel,'endpoint_summary':summary},indent=2))
if __name__=='__main__':main()
