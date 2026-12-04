"""Reanalyse recorded NS-GRAV-18 snapshots. No new PDE trajectory or rigorous quadrature bound."""
import numpy as np
import json,sys
from pathlib import Path

def analyse(d,threshold=1e-12,refine=16):
    out=[]
    for j in (1,2,3):
        rows=d['rows']; eligible=[i for i,r in enumerate(rows) if r['ports'][j]['E_high']>threshold and r['ports'][j-1]['E_high']>threshold]
        if not eligible:continue
        start=eligible[0]; stop=start
        while stop+1 in eligible:stop+=1
        if stop==start:continue
        rows=rows[start:stop+1]; t=np.array([r['t'] for r in rows]);p=[r['ports'][j] for r in rows]
        a=np.array([v['mu']-v['gamma'] for v in p]); prev=np.sqrt(2*np.array([r['ports'][j-1]['E_high'] for r in rows])); u=np.sqrt(2*np.array([v['E_high'] for v in p])); b=np.array([v['source_norm'] for v in p])/prev; bs=np.maximum(0,np.array([v['amplitude_feed'] for v in p]))/prev
        F=np.array([v['amplitude_feed'] for v in p]); I=0.; maxI=0.; transient=1.; initial=1.; rnorm=0.;rsign=0.; rnmax=0.;rsmax=0.; uhat=u[0]; err=0.
        for i in range(len(t)-1):
            dt=(t[i+1]-t[i])/refine
            for n in range(refine):
                x=(n+.5)/refine; aa=(1-x)*a[i]+x*a[i+1]; bb=(1-x)*b[i]+x*b[i+1]; ss=(1-x)*bs[i]+x*bs[i+1]; ff=(1-x)*F[i]+x*F[i+1]
                e=np.exp(-aa*dt); w=dt if abs(aa)<1e-14 else -np.expm1(-aa*dt)/aa
                rnorm=e*rnorm+w*bb; rsign=e*rsign+w*ss; rnmax=max(rnmax,rnorm);rsmax=max(rsmax,rsign)
                I+=aa*dt
                maxI=max(maxI,I); transient=max(transient,float(np.exp(maxI-I))); initial=max(initial,float(np.exp(-I)))
                uhat=e*uhat+w*ff
            err=max(err,abs(uhat-u[i+1]))
        out.append(dict(K=p[0]['K'],t0=float(t[0]),T=float(t[-1]),samples=len(t),max_initial_factor=initial,max_any_interval_factor=transient,end_factor=float(np.exp(-I)),norm_kernel_gain=float(rnmax),observed_positive_feed_gain=float(rsmax),max_amplitude_reconstruction_error=float(err),max_amplitude=float(u.max()),peak_instant_gain=float(np.max([v['gamma']/v['mu'] for v in p])),end_amplitude=float(u[-1])))
    return dict(case=d['case'],N=d['N'],dt=d['dt'],refine=refine,ports=out)

if __name__=='__main__':
    output=[]
    for fn in sys.argv[1:]:
        d=json.loads(Path(fn).read_text()); a=analyse(d,refine=16); fine=analyse(d,refine=64)
        for x,y in zip(a['ports'],fine['ports']):
            x['quadrature_refinement_change']=max(abs(x[k]-y[k]) for k in ('norm_kernel_gain','observed_positive_feed_gain','max_any_interval_factor','end_factor'))
        output.append(a)
    print(json.dumps(output,indent=2))
