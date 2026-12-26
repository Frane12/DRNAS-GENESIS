"""MUTUAL-BRAKE21: common initial Fourier field and signed recharge overlaps."""
import argparse,csv,hashlib,importlib.util,json,math,sys
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
def mod(name,path):
    q=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(q);q.loader.exec_module(m);return m
T20=mod('transient20',HERE.parent/'TRANSIENT-CAPTURE20/replay.py')
class InitialOnly(Exception): pass
def initial(eng):
    sys.path.insert(0,str(eng))
    import autoflag
    engine=autoflag.load_base()
    ref=None;checks={}
    for n in (32,48,64):
        def observer(row,a,*rest):
            nonlocal ref
            assert row['t']==0
            kk=np.rint(np.fft.fftfreq(n)*n);mask=np.logical_and.reduce(np.broadcast_arrays(abs(kk[:,None,None])<=3,abs(kk[None,:,None])<=3,abs(kk[None,None,:])<=3))
            modes=np.r_[np.arange(n-3,n),np.arange(4)]
            core=np.ascontiguousarray(a[:,modes][:,:,modes][:,:,:,modes])
            if ref is None:ref=core.copy()
            err=float(np.max(abs(core-ref))); mismatch=float(np.max(abs(a[:,~mask])))
            assert err<1e-12 and mismatch<1e-12 and abs(row['E']-.5)<1e-12
            checks[str(n)]=dict(coefficient_max_abs_error=err,off_support_max_abs=mismatch,
                                E=row['E'],Z=row['Z'],initial_H=row['H'])
            raise InitialOnly
        try:engine.run(n,.025,'random',.0025,.0025,None,seed=42,amplitude=1.,observer=observer)
        except InitialOnly:pass
        else:raise RuntimeError('No initial observer')
    return dict(seed=42,amplitude_RMS=1.,nu=.025,spectrum_support='|k_i|≤3, verified',
                reference_n=32,reference_fourier_SHA256=hashlib.sha256(ref.tobytes()).hexdigest(),checks=checks)

def same_sign(seq):
    # Simultaneous positive sampled interpolants, not a phase/causality assertion.
    whole=[];items=[];cur=None
    for a,b in zip(seq,seq[1:]):
        knots=T20.C19.roots(a,b,[(k,0.) for k in ('H','NL','viscous')])
        for x,y in zip(knots,knots[1:]):
            p,q=T20.C19.interpolate(a,b,x),T20.C19.interpolate(a,b,y)
            d=q['t']-p['t'];mid=T20.C19.interpolate(a,b,(x+y)/2)
            if mid['NL']<=0 or mid['viscous']<=0:cur=None;continue
            active=mid['H']>0
            cell=dict(t0=p['t'],t1=q['t'],active=active,dt=d,dtau=q['tau']-p['tau'],
                      NL=.5*d*(p['NL']+q['NL']),viscous=.5*d*(p['viscous']+q['viscous']),
                      total=.5*d*(p['Gprime']+q['Gprime']),residual=.5*d*(p['residual']+q['residual']),
                      max_NL=max(p['NL'],q['NL']),max_viscous=max(p['viscous'],q['viscous']),max_total=max(p['Gprime'],q['Gprime']))
            items.append(cell)
            if cur is None or cur['active']!=active:
                cur=cell.copy();whole.append(cur)
            else:
                cur['t1']=cell['t1']
                for k in ('dt','dtau','NL','viscous','total','residual'):cur[k]+=cell[k]
                for k in ('max_NL','max_viscous','max_total'):cur[k]=max(cur[k],cell[k])
    for cell in whole:
        cell['right_censored']=math.isclose(cell['t1'],seq[-1]['t'],abs_tol=1e-13)
        cell['left_censored']=math.isclose(cell['t0'],seq[0]['t'],abs_tol=1e-13)
    return dict(intervals=whole,total_duration=math.fsum(r['dt'] for r in items),
                H_active_duration=math.fsum(r['dt'] for r in items if r['active']),
                H_inactive_duration=math.fsum(r['dt'] for r in items if not r['active']),
                terminal_overlap=bool(whole and whole[-1]['right_censored']))

def read(spec,rows,stride):
    assert spec['case']=='random' and spec['seed']==42 and spec['amplitude']==1 and abs(float(spec['nu'].split('/')[0])/float(spec['nu'].split('/')[1])-.025)<1e-15
    s,ledger=T20.summarise(spec,rows,stride)
    seq=[dict(T20.S18.budget(r,.025),tau=r['tau'],E=r['E'],omega_max=r['omega_max']) for r in rows]
    s['same_sign_native']=same_sign(seq)
    s['same_sign_common']=same_sign(seq[::stride])
    return s,seq,ledger
def test():
    a=[dict(t=0.,tau=0.,H=1.,NL=-1.,viscous=1.,Gprime=0.,residual=0.),dict(t=1.,tau=2.,H=-1.,NL=3.,viscous=1.,Gprime=4.,residual=0.)]
    d=same_sign(a)
    assert d['total_duration']==.75 and d['H_active_duration']==.25 and d['H_inactive_duration']==.5
    assert d['intervals'][0]['t0']==.25 and d['intervals'][-1]['dtau']==1. and d['terminal_overlap']
def main():
    p=argparse.ArgumentParser();p.add_argument('--engine',type=Path);p.add_argument('--dns',type=Path);p.add_argument('--out',type=Path);p.add_argument('--stride',type=int,default=1);a=p.parse_args();test()
    if not (a.engine or a.dns):return
    a.out.mkdir(parents=True,exist_ok=True)
    if a.engine:
        s=initial(a.engine);(a.out/'initial_spectrum.json').write_text(json.dumps(s,indent=2));print(json.dumps(s),flush=True)
    if a.dns:
        spec,rows,broken=T20.stream(a.dns);s,seq,ledger=read(spec,rows,a.stride);s['terminal_json_truncated']=broken
        for nm,data in [('mutual-native.csv',seq),('mutual-ledger.csv',ledger)]:
            with (a.out/nm).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=data[0]);w.writeheader();w.writerows(data)
        (a.out/'mutual-summary.json').write_text(json.dumps(s,indent=2,allow_nan=False))
        print(json.dumps({k:s[k] for k in ('native_T','completed','peak_G','Jplus_common','reactivations_sampled','same_sign_common')}),flush=True)
if __name__=='__main__':main()
