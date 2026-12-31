"""Recontract stored tensors, verify the directed MMH cycle and its completions.

Run python mm_cycle_audit.py --write once for the ledger, then without flags
to check it against the raw tensors. Requires Python 3, numpy >=2, scipy.
"""
import csv
import hashlib
import io
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.integrate import quad, simpson

BASE = Path(__file__).resolve().parent
M, H = 1, 2
A, B = 0, 1
NU = .002


def get(path):
    return json.loads((BASE / path).read_text())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def verify(files, manifest):
    hashes = get(manifest)['sha256']
    state = {}
    for name in files:
        data = (BASE/name).read_bytes()
        if sha(data) == hashes[name]:
            state[name] = 'byte_exact'
        elif name in ['zone_adjoint.py', 'zone_vector.py'] and sha(data+b'\n') == hashes[name]:
            state[name] = 'matches_with_one_extra_final_LF'
        else:
            raise ValueError('Manifest mismatch: '+name)
    return state


def read_dense():
    chunks = [get(f'multilevel_128_dense_part_{k}.json') for k in range(1, 6)]
    flat = dict(chunks[0], rows=[])
    for one in chunks:
        assert dict(one, rows=[]) == dict(flat, rows=[])
        flat['rows'].extend(one['rows'])
    data = (json.dumps(flat, separators=(',', ':'))+'\n').encode()
    assert sha(data) == get('multilevel_summary.json')['sha256']['multilevel_128_minmod_8.json']
    assert len(flat['rows']) == 17
    return flat


def close(x, y, tol=1e-13):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def dissect(row, n):
    z,e,p,pe,sz,se,v,ve,m,me = [np.array(row[name]) for name in
        ('CZ','CE','CPZ','CPE','SZ','SE','VZ','VE','MZ','ME')]
    assert all(t.shape == (2,2,3,3,3,3) for t in (z,e,p,pe))
    assert all(t.shape == (2,3,3) for t in (sz,se,v,ve,m,me))
    cross = ~np.eye(3, dtype=bool)
    for tensor in (z,e,p,pe):
        close(tensor.sum((0,1))[cross],0)
    for tensor in (sz,se,v,ve):
        close(tensor.sum(0)[cross],0)
    close(m.sum(0),0)
    close(me.sum(0),0)
    close(p.sum((0,1)),0)
    close(pe.sum((0,1)),0)
    close(ve.sum(0),-2*NU*sz.sum(0))
    close(e.sum(),0)
    # Global kinetic antisymmetry after summing ALL receivers and sources.
    ke=e.sum((0,1,3))
    close(ke+ke.transpose(2,1,0),0)
    close(z[:,:,H,H].sum((2,3)),row['high_channel'])
    close(p[:,:,H,H].sum((2,3)),row['high_pressure'])
    c=z.sum((1,4,5))
    rate=c+v+m
    globalZ=sz.sum()
    y=rate.sum()
    ab=z[B,A,H,H]
    bz=z.sum((0,1,3))
    up,back,adv=bz[H,M,M],bz[M,M,H],bz[M,H,M]
    cycle=up+back+adv
    close(ke[H,M,M],-ke[M,M,H])
    close(ke[M,H,M],0)
    # A common spectral shift annihilates the corresponding kinetic sum.
    shift=sz[:,M:,M:].sum()/se[:,M:,M:].sum()
    shifted=bz-shift*ke
    close(cycle,shifted[H,M,M]+shifted[M,M,H]+shifted[M,H,M])
    # Native Laplacian moments. All of V is included, without applying
    # a continuum convolution constant to a finite discrete grid.
    def width(lo):
        U=2*se[:,lo:,lo:].sum()
        G=2*sz[:,lo:,lo:].sum()
        norm2=-v[:,lo:,lo:].sum()/NU
        s2=G/U
        d2=norm2/G-s2
        assert d2>=0
        return np.sqrt(s2),np.sqrt(d2)
    s_all,d_all=width(0)
    s_mv,d_mv=width(1)
    return dict(N=n,k=row['k'],t=row['t'],Z=globalZ,Y=y,H_global=y/(2*globalZ**2),
                Z_B=sz[B].sum(),Y_B=rate[B].sum(),Z_B_high=sz[B,H,H],
                Y_B_high=rate[B,H,H],C_B_high=c[B,H,H],V_B_high=v[B,H,H],
                M_B_high=m[B,H,H],AB_high=ab.sum(),BB_high=z[B,B,H,H].sum(),
                AB_MM=ab[M,M],AB_MM_pressure=p[B,A,H,H,M,M],AB_MM_ratio=ab[M,M]/ab.sum(),
                MM_abs_rank=1+int(np.sum(abs(ab)>abs(ab[M,M]))),
                cross_nonlin=c[B][cross].sum(),cross_visc=v[B][cross].sum(),
                cross_marker=m[B][cross].sum(),cross_full=rate[B][cross].sum(),
                MM_to_H=up,MH_to_M=back,HM_to_M=adv,cycle=cycle,
                energy_to_H=ke[H,M,M],energy_return=ke[M,M,H],
                normalized_cycle=cycle/(2*globalZ**2),H_other=(y-cycle)/(2*globalZ**2),
                Y_H_global=rate[:,H,H].sum(),V_global=v.sum(),C_global=c.sum(),
                s_all=s_all,d_all=d_all,s_MV=s_mv,d_MV=d_mv,
                stored_force_rel=row['checks']['projected_force_rel'])


def channel_integrals(name, native):
    records=get(name)['rows']
    t=np.array([r['t'] for r in records])
    assert np.all(np.diff(t)>0)
    if 'minmod' in name:
        for i in native:
            r=next(r for r in records if r['k']==i['k'])
            close([i['AB_high'],i['BB_high'],i['V_B_high'],i['M_B_high'],i['Y_B_high'],i['Z_B_high']],
                  [*r['channel'][B],r['visc_zone'][B],-r['label_flux'],r['material_rate'][B],r['Z_zone'][B]])
    y=np.array([[*r['channel'][B],r['visc_zone'][B],-r['label_flux'],r['material_rate'][B]] for r in records])
    close(y[:,:4].sum(1),y[:,4])
    dz=records[-1]['Z_zone'][B]-records[0]['Z_zone'][B]
    out=[]
    for step in (1,2,4,8):
        x=t[::step]
        for rule in ('trap','simpson'):
            a=(np.trapezoid(y[::step],x,axis=0) if rule=='trap' else
               simpson(y[::step],x=x,axis=0))
            out.append(dict(series=name,rule=rule,count=len(x),AB=a[0],BB=a[1],V=a[2],
                            C_plus_V=sum(a[:3]),marker=a[3],total=a[4],delta=dz,error=a[4]-dz))
    return out


def integrate(rows):
    t=np.array([r['t'] for r in rows])
    assert np.all(np.diff(t)>0)
    def val(key):
        return np.array([r[key] for r in rows])
    integ={k:np.trapezoid(val(k),t) for k in rows[0]
           if k not in ('k','t','N','s_MV','d_MV','s_all','d_all','AB_MM_ratio','MM_abs_rank','stored_force_rel')}
    def count(k):
        return int(sum(val(k)>0))
    i=integ
    close(i['C_B_high'],i['AB_high']+i['BB_high'])
    close(i['H_global'],i['normalized_cycle']+i['H_other'])
    return dict(samples=len(rows),N=rows[0]['N'],positive={k:count(k) for k in
                ('AB_MM','AB_MM_pressure','cross_nonlin','cross_full','Y_B_high','Y_B',
                 'cycle','H_global','Y_H_global')},MM_largest=int(sum(val('MM_abs_rank')==1)),
                integral=i,ratio_AB=i['AB_MM']/i['AB_high'],ratio_all_B=i['AB_MM']/i['C_B_high'],
                ratio_B_both_MM=(np.trapezoid(val('MM_to_H_B'),t)/i['C_B_high']),
                ratio_back=i['MH_to_M']/i['MM_to_H'],ratio_cycle=i['cycle']/i['MM_to_H'],
                H_primitive=.5/rows[0]['Z']-.5/rows[-1]['Z'],
                delta_B_high=rows[-1]['Z_B_high']-rows[0]['Z_B_high'],
                cross_full_switches=[[t[k],t[k+1]] for k in np.flatnonzero(np.diff(np.sign(val('cross_full'))))],
                max_archived_projected_residual=max(val('stored_force_rel')))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def fourier(i,j):
    """Exact zero-phase periodic data. Coefficients represented by real,imag pairs."""
    p,q,h=(3,0,0),(1,3,0),(4,3,0)
    modes={}
    for k,a,band in [(p,(0,1,i),M),(q,(-3,1,j),M),(h,(-3,4,0),H)]:
        assert dot(k,a)==0
        for sign in (-1,1):
            modes[tuple(sign*x for x in k)]=(band,a,(Q(0),Q(-sign,2)) if band==H else (Q(1,2),Q(0)))
    def multiply(x,y):
        return x[0]*y[0]-x[1]*y[1],x[0]*y[1]+x[1]*y[0]
    def moment(power):
        return sum(dot(k,k)**power*dot(a,a)*dot(z,z) for k,(_,a,z) in modes.items())
    ce,cz={},{}
    for k,(b,a,z) in modes.items():
        for l,(d,c,v) in modes.items():
            n=tuple(x+y for x,y in zip(k,l))
            if n not in modes:
                continue
            r,u,w=modes[n]
            sol=[x-Q(dot(n,c),dot(n,n))*y for x,y in zip(c,n)]
            assert dot(n,sol)==0
            # Re(conj(w) * (-i) * z*v)
            scalar=multiply((w[0],-w[1]),multiply(z,v))[1]*dot(a,l)*dot(u,sol)
            key=(r,b,d)
            ce[key]=ce.get(key,0)+scalar
            cz[key]=cz.get(key,0)+dot(n,n)*scalar
    keys=[(H,M,M),(M,M,H),(M,H,M)]
    assert sum(ce.values())==0
    assert [4*cz[k] for k in keys]==[75,-66,-9*(1+i*j)]
    return dict(i=i,j=j,twice_E=str(moment(0)),twice_Z=str(moment(1)),A=str(moment(2)),
                E_placements=[str(ce[k]) for k in keys],Z_placements=[str(cz[k]) for k in keys],
                P=str(sum(cz.values())),Y_nu_1e_4=str(sum(cz.values())-Q(1,10000)*moment(2)))


def weight_test():
    # r -> 1/r pairs the two halves after scaling s to one.
    out=[]
    for d in (.001,.01,.1,1.,2.,10.,100.):
        f=lambda r:(1+r*r)/(((1-r)*(1+r))**2+(d*r)**2)
        val,err=quad(f,0,1,epsrel=1.e-12)
        close(val,math.pi/(2*d),1e-10)
        out.append(dict(d_over_s=d,relative=val*2*d/math.pi-1,quad_est=err))
    return out


def csv_rows(rows):
    out=io.StringIO()
    w=csv.DictWriter(out,fieldnames=rows[0],lineterminator='\n')
    w.writeheader()
    for r in rows:
        w.writerow({k:format(v,'.13g') if isinstance(v,(float,np.floating)) else v for k,v in r.items()})
    return out.getvalue()


def record(name,text):
    if '--write' in sys.argv:
        (BASE/name).write_text(text)
    else:
        assert (BASE/name).read_text()==text,'Stale '+name


def main():
    names=[f'multilevel_{n}_minmod.json' for n in (96,128,160)]
    checks=verify(names+['zone_adjoint.py','zone_vector.py','zone_multilevel.py',
                        'zone_multilevel_dense.py','zone_channels.py'],'multilevel_summary.json')
    channels=[f'channels_{n}_minmod_2.json' for n in (96,128,160)]+['channels_128_upwind_1.json']
    checks.update(verify(channels,'channels_summary.json'))
    dense=read_dense()
    checks['reassembled_multilevel_128_minmod_8.json']='byte_exact'
    allrows={}
    for name in names+[None]:
        d=get(name) if name else dense
        assert d['band_edges']==[0,4,16,'infinity'] and d['method']=='minmod'
        assert d['layout']==['receiver_region','source_region','test_band_r','output_band_s',
                             'advecting_band_p','transported_band_q']
        rows=[]
        for r in d['rows']:
            out=dissect(r,d['N'])
            out['MM_to_H_B']=np.asarray(r['CZ'])[B,:,H,H,M,M].sum()
            rows.append(out)
        if name is None:
            for x,y in zip(rows[::8],allrows[128]):
                assert x['k']==y['k']
                close(list(x.values()),list(y.values()))
        allrows[d['N']]=rows
    audits=[integrate(rows) for rows in allrows.values()]
    summary=audits[1]
    assert summary['MM_largest']==summary['positive']['AB_MM']==17
    assert summary['positive']['cross_nonlin']==summary['positive']['H_global']==0
    assert summary['positive']['cross_full']==12 and summary['positive']['Y_B_high']==15
    close(summary['ratio_AB'],.944339686663,1e-11)
    t=np.array([r['t'] for r in allrows[128]])
    a,b=[np.array([r[k] for r in allrows[128]]) for k in ('AB_MM','AB_high')]
    ratios={str(len(t[::i])): np.trapezoid(a[::i],t[::i])/np.trapezoid(b[::i],t[::i])
            for i in [1,2,4,8]}
    ratios['17_simpson']=simpson(a,x=t)/simpson(b,x=t)
    controls=[v for f in channels for v in channel_integrals(f,allrows[int(f.split('_')[1])])]
    results=dict(manifests=checks,tensors=audits,AB_signed_ratios=ratios,
                 exact_controls=[fourier(i,3) for i in [-3,3]],weight=weight_test())
    record('mm_signed_samples.csv',csv_rows(sum(allrows.values(),[])))
    record('mm_zone_controls.csv',csv_rows(controls))
    record('mm_cycle_results.json',json.dumps(results,indent=2,allow_nan=False,
           default=lambda x:x.item())+'\n')
    print('23 distinct tensors, 3 repeated knots, 32 quadratures, two exact triads and seven radial checks.')
    print('128: A->B %.6f, same term / all B %.6f, complete cycle / high intake %.6f' %
          (summary['ratio_AB'],summary['ratio_all_B'],summary['ratio_cycle']))


if __name__=='__main__':
    main()
