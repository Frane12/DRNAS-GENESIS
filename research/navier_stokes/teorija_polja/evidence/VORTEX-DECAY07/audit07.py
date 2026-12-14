"""Independent time-window, Fourier support and balance checks for VORTEX-DECAY07."""
from fractions import Fraction as R
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from shear07 import combine
import json,csv,sys
def read(p):return json.loads(Path(p).read_text())
def flow(nx,ny,nz,a,dt=.025,tag=''):
    return read(f'flow07-{nx}-{ny}-{nz}-{float(a)}-{float(dt)}{tag}.json')['rows']
def shear(M):
    d=read(f'shear07-{M}.json')
    a=[.75,1/3] if M==80 else [.1/1.5**(i/2)/k**(1/3) for i,k in enumerate(d['ks'])]
    return combine(d,a)
def arr(r,key):return np.array([s[key] for s in r])
def summary(r,nu):
    y=arr(r,'Y');t=arr(r,'t');e=arr(r,'E');dy=arr(r,'dY')
    assert np.all(np.diff(e)<0) and np.all(y>0)
    idx=np.where(np.diff(np.sign(np.diff(y))))[0]+1
    def at(j):return dict(index=int(j),t=t[j],Y=y[j],E=e[j],fraction_spent=(e[0]-e[j])/e[0])
    peaks=idx[y[idx]>y[idx-1]];valleys=idx[y[idx]<y[idx-1]]
    rec=[]
    for j in valleys:
        p=int(y[:j].argmax());later=np.flatnonzero(y[j:]>y[p])
        if len(later):
            k=j+later[0]
            m=k+int(np.flatnonzero(y[k+1:]<y[k:-1])[0]) if np.any(y[k+1:]<y[k:-1]) else len(y)-1
            rec.append(dict(old=at(p),low=at(j),first_sample_above=at(k),high=at(m),
               low_to_cross_fraction=1-e[k]/e[j],low_to_cross_delta=e[j]-e[k],
               low_to_high_fraction=1-e[m]/e[j],relative_record=y[m]/y[p]-1))
    a=dict(initial=at(0),last=at(-1),peaks=[at(j) for j in peaks],valleys=[at(j) for j in valleys],recoveries=rec,
           abs_energy_residual=abs(e[0]-e[-1]-nu*simpson(y,x=t)),
           abs_enstrophy_residual=abs(y[-1]-y[0]-simpson(dy,x=t)))
    if 'Xedge' in r[0]:
        a.update(max_X_edge_share=max(v['Xedge'] for v in r),max_Y_edge_share=max(v['Yedge'] for v in r),
                 max_nonlinear_energy_defect=max(v['Edef'] for v in r))
    if 'parts' in r[0]:
        a.update(max_Y_edge_share=max(v['edge']/v['Y'] for v in r),contributions_at_peaks=[r[j]['parts'] for j in peaks])
    return a
def err(a,b):
    if len(a)>len(b):a,b=b,a
    s=(len(b)-1)//(len(a)-1);b=b[::s]
    assert len(a)==len(b) and np.allclose(arr(a,'t'),arr(b,'t'))
    return {f'max_abs_{key}':float(abs(arr(a,key)-arr(b,key)).max()) for key in ['Y','E']}
def old(n):
    rows=read(f'signed05-{n}-1.json')['rows']
    t=arr(rows,'t');e=arr(read(f'lat-{n}-0.005.json')['rows'],'energy')[:len(t)]
    y=arr(rows,'Y');m=np.argmin(y[:np.argmax(y)]);k=np.flatnonzero(y>y[0])[0]
    return dict(n=n,first_low_t=t[m],first_low_Y=y[m],cross_t=t[k],cross_Y=y[k],
                recovery_fraction=1-e[k]/e[m],peak_t=t[y.argmax()],peak_Y=y.max(),late_max_Y=y[100:].max())
def time_budget(r):
    a=arr(r,'t')
    out=[]
    for start,end in [(2.625,3.375),(2.175,3.825),(3.825,5.375),(3.825,7.675)]:
        m=(a>=start-1e-10)&(a<=end+1e-10)
        t,y,p,d=[arr(r,k)[m] for k in ['t','Y','P','visc']]
        assert abs(t[0]-start)<1e-10 and abs(t[-1]-end)<1e-10
        g=2*simpson(p/y,x=t);l=2*simpson(d/y,x=t)
        err=abs(g-l-np.log(y[-1]/y[0]))
        assert err<2e-6
        row=dict(start=start,end=end,samples=len(y),min_ratio=min(p/d),max_ratio=max(p/d),
                 log_prod=g,log_diss=l,log_error=err,relative_change=y[-1]/y[0]-1)
        if start==2.625:
            assert max(p/d)<.8
            row.update(conditional_relative_change_cap=np.exp(-.2*l)-1)
            assert row['relative_change']<=row['conditional_relative_change_cap']
        out.append(row)
    return out
def main(partial=False):
    a=flow(36,96,18,.01);b=flow(48,120,24,.01);c=flow(60,144,36,.01)
    h=flow(48,120,24,.01,.0125);u=flow(36,144,6,0)
    pair={'coarse':a,'medium':b,'fine':c,'medium_half_dt':h,'planar':u}
    aux={}
    for tag in ['-no1','-no6']:
        for dims in [(48,120,24),(60,144,36)]:
            aux[str(dims[0])+tag]=flow(*dims,.01,tag=tag)
    stress={}
    for dims in [(48,120,24),(60,144,36),(72,144,72),(84,150,90)]:
        try:v=flow(*dims,.1)
        except FileNotFoundError:
            if partial:continue
            raise
        stress[str(dims[0])]=dict(max_X_edge_share=float(arr(v,'Xedge').max()),max_Y_edge_share=float(arr(v,'Yedge').max()),
                              Y_end=v[-1]['Y'],first_max_t=summary(v,.003)['peaks'][0]['t'])
    s=flow(48,120,24,.01,tag='-strain')
    assert err(s,b)['max_abs_Y']<1e-10
    check=[r for r in s if 'det_source' in r]
    assert len(check)==91
    det=dict(samples=len(check),max_abs_err=max(abs(v['P']-v['det_source'])for v in check),max_b=max(v['strain_alignment'] for v in check))
    assert det['max_b']<=1.000000001
    J=[320,480,640,960]
    p={m:shear(m) for m in J}
    assert R(27,128)*R(1,108)**2==R(1,55296)
    assert R(3,2048)/R(1,55296)==81
    for j in range(1,1001):
        r=1+R(j,100)
        assert 0< R(256,27)*(r-1)/r**4<=1
    report=dict(convention='T3 spatial means, sampled extrema, Y = mean square vorticity',
      old=[old(n) for n in [192,256]],C=1/(55296*np.pi**2),flow={k:summary(v,.003)for k,v in pair.items()},
      convergence=dict(coarse_fine=err(a,c),medium_fine=err(b,c),half_dt=err(b,h),planar_1D=err(u,shear(80))),
      time_budget={k:time_budget(v) for k,v in pair.items() if k!='planar'},strain=det,omit={k:summary(v,.003)for k,v in aux.items()},stress=stress,
      three={m:summary(v,1e-5)for m,v in p.items()},three_errors={m:err(p[m],p[960])for m in J[:-1]})
    assert len(report['flow']['fine']['peaks'])==2
    assert len(report['three'][960]['peaks'])==3
    assert report['three_errors'][640]['max_abs_Y']<3.e-5
    assert all(len(q['peaks'])==1 for q in report['omit'].values())
    assert report['convergence']['medium_fine']['max_abs_Y']<1.e-4
    if not partial:
        Path('audit07.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
        for fname,vals,keys in [('records07.csv',c,['t','Y','E','P','visc','dY']),('three07.csv',p[960],['t','Y','E','k1','k7','k49'])]:
            with open(fname,'w',newline='') as f:
                out=csv.writer(f,lineterminator='\n');out.writerow(keys)
                for r in vals:
                    w=([r[x]for x in keys[:3]]+r['parts']) if 'parts' in r else [r[x]for x in keys]
                    out.writerow([format(v,'.11g') for v in w])
    print(report['convergence'],det,stress)
    print(report['flow']['fine']);print(report['three_errors'])
if __name__=='__main__':main('--partial' in sys.argv)
