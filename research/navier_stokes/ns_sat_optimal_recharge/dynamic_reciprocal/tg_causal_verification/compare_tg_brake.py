"""Cross-solver comparison on common actual samples, no extrapolated checkpoints.
Inputs are artifact directories named as in the two original TG workflows.
"""
import argparse,csv,json,re
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
def number(x):
    try:return float(x)
    except (ValueError,TypeError):return None
def readcsv(p):
    with p.open() as f:return [{k:number(v) for k,v in r.items()} for r in csv.DictReader(f)]
def key(t):return round(t,9)
def bracket(x):
    l,r=x['t_left'],x['t_right'];h,k=x['H_left'],x['H_right']
    return dict(left=l,right=r,H_left=h,H_right=k,linear_estimate=l-h*(r-l)/(k-h) if k!=h else None,direction='positive_to_nonpositive' if h>0 and k<=0 else 'nonpositive_to_positive')
def discover(root):
    cases=[]
    for artifact in root.iterdir():
        if not artifact.is_dir():continue
        p=re.fullmatch(r'pseudo-TG-N(\d+)-dt([0-9.]+)',artifact.name)
        m=re.fullmatch(r'TG-MAC-N(\d+)-(base|half)',artifact.name)
        if not (p or m):continue
        solver='pseudo'if p else'mac';n=int((p or m).group(1));dt=float(p.group(2))if p else(.004 if m.group(2)=='base' else .002)
        data_root=artifact if p else artifact/'result'
        if m and not data_root.is_dir(): data_root=artifact
        csvpath=list(data_root.rglob('trajectory.csv' if p else 'diagnostics.csv'))
        natpath=list(data_root.rglob('native_steps.csv')) if m else csvpath
        if not csvpath or not natpath:continue
        assert len(csvpath)==len(natpath)==1
        rows=readcsv(csvpath[0]);native=readcsv(natpath[0])
        if not rows or not native:continue
        summarypath=list(data_root.rglob('summary.json'));summary=json.loads(summarypath[0].read_text())if len(summarypath)==1 else {}
        native=[r for r in native if r.get('t') is not None and r.get('H') is not None]
        rows=[r for r in rows if r.get('t') is not None and r.get('H') is not None]
        assert all(a['t']<b['t'] for a,b in zip(rows,rows[1:]))
        actual=native[-1]['t'];br=[bracket(x) for x in summary.get('crossings',[])]
        last_down=next((x for x in reversed(br) if x['direction']=='positive_to_nonpositive'),None)
        if last_down:
            future=[r['H'] for r in native if r['t']>=last_down['right']]
            remained_nonpos=all(h<=0 for h in future)
        else:remained_nonpos=None
        detailed=[]
        ds=list(artifact.rglob('signed_diagnostics.json'))
        if len(ds)==1:
            raw=json.loads(ds[0].read_text())
            if isinstance(raw,list):detailed=raw
        cases.append(dict(solver=solver,n=n,dt=dt,rows=rows,native=native,summary=summary,actual=actual,
            signed=detailed,brackets=br,last_down=last_down,nonpositive_to_end=remained_nonpos,status=summary.get('reason',summary.get('status','partial')),
            max_H=max(r['H'] for r in native),final_H=native[-1]['H'],J_final=native[-1].get('J_segment')))
    return sorted(cases,key=lambda c:(c['solver'],c['n'],-c['dt']))
def compare(a,b):
    # Reconstructed common H in MAC diagnostics, actual spectral H in pseudo.
    x={key(r['t']):r for r in a['rows']};y={key(r['t']):r for r in b['rows']}
    common=sorted(x.keys()&y.keys())
    if not common:return None
    d={}
    for col in ['E','Z','P','D','H','F0','GB']:
        z=[(x[t].get(col),y[t].get(col)) for t in common]
        z=[(s,r)for s,r in z if s is not None and r is not None]
        if z:
            gap=max(abs(s-r)for s,r in z);scale=max(max(abs(s),abs(r))for s,r in z)
            d[col]={'max_absolute':gap,'normalized_to_max_amplitude':gap/scale if scale else None,'samples':len(z)}
    return dict(a=[a[k]for k in ('solver','n','dt')],b=[b[k]for k in ('solver','n','dt')],last_common=common[-1],n_common=len(common),errors=d)
def run(root,out):
    out.mkdir(parents=True,exist_ok=True);cs=discover(root);pairs=[]
    for i,a in enumerate(cs):
        for b in cs[i+1:]:
            tm=a['solver']==b['solver']and a['n']==b['n']and a['dt']!=b['dt']
            sp=a['solver']==b['solver']and a['dt']==b['dt']and a['n']!=b['n']
            cr=a['solver']!=b['solver']and a['n']==b['n']and a['dt']==b['dt']
            if tm or sp or cr:
                d=compare(a,b)
                if d:d['type']='time'if tm else 'space'if sp else 'cross_solver';pairs.append(d)
    summary=[{k:v for k,v in c.items() if k not in ('rows','native','summary','signed')}for c in cs]
    (out/'comparison.json').write_text(json.dumps(dict(cases=summary,pairs=pairs),indent=2))
    signed=[]
    for c in cs:
        dct={key(r['t']):r for r in c['signed'] if 't'in r}
        for b in c['brackets']:
            for side in ('left','right'):
                r=dct.get(key(b[side]))
                if r:
                    signed.append(dict(solver=c['solver'],n=c['n'],dt=c['dt'],bracket=b,side=side,diagnostic=r))
    (out/'signed_crossings.json').write_text(json.dumps(signed,indent=2))
    with (out/'crossings.csv').open('w',newline='')as f:
        cols=['solver','n','dt','actual','status','left','right','H_left','H_right','direction','linear_estimate','nonpositive_to_end']
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        for c in cs:
            for b in c['brackets']or[{}]:w.writerow({**{k:c[k]for k in ('solver','n','dt','actual','status','nonpositive_to_end')},**b})
    fig,ax=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    color={32:'tab:blue',48:'tab:orange',64:'tab:green',96:'tab:red',128:'tab:purple',192:'tab:brown'}
    for c in cs:
        st='-'if c['dt']==.004 else'--';lab=f"N{c['n']} dt={c['dt']}"
        a=ax[0,0]if c['solver']=='pseudo'else ax[0,1]
        a.plot([r['t']for r in c['native']],[r['H']for r in c['native']],st,color=color.get(c['n']),label=lab)
        if c['actual']<8-1e-8:a.scatter(c['actual'],c['final_H'],marker='x',color=color.get(c['n']))
        for i,k in enumerate(['Z','D']):
            a=ax[1,i];a.plot([r['t']for r in c['rows']],[r.get(k,np.nan)for r in c['rows']],st,color=color.get(c['n']),alpha=1 if c['solver']=='pseudo' else .5,label=f"{c['solver']} {lab}")
    for a,title in zip(ax.ravel(),['Pseudospectral native H','MAC discrete native H','Common reconstruction Z','Common reconstruction D']):
        a.set(title=title,xlabel='Physical time');a.grid(alpha=.22);a.legend(fontsize=6,ncol=2)
    for a in ax[0]:a.axhline(0,color='k',linewidth=.7)
    fig.suptitle("Taylor–Green ν=.01 — real accepted horizons only; x denotes early stop")
    fig.savefig(out/'TG-cross-solver-brake.png',dpi=180)
    print(json.dumps(summary,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');a=p.parse_args();run(Path(a.input),Path(a.output))
