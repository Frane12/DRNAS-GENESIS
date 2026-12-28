#!/usr/bin/env python3
"""Higher-spatial pilot from immutable exact t=0. One gated finite checkpoint."""
import argparse,csv,json,pathlib,math,time,hashlib,io
import numpy as np
import NEMESIS_first_doubling_refinement as old
import NEMESIS_dense_Rsharp_second_record_pilot as d
TREF=.06079715862989426; TPILOT=.065; H0=2.; Z0=d.Z0; NU=d.NU
LANES={'N384-primary':(384,1.75e-5,8),'N384-half':(384,8.75e-6,16),'N416-spatial':(416,1.75e-5,8)}
REF={'N384-primary':'N320-primary','N384-half':'N320-half','N416-spatial':'N352-spatial'}
GATE_H2=1e-6; GATE_SIGNED=5e-7
REF_P=19.279754809665356; REF_B=100.8549512584648; REF_R=-81.57519644879945
def read(p):return json.loads(p.read_text())
def dump(p,x):p.write_text(json.dumps(x,indent=2,sort_keys=True))
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def savehist(out,hist,rows):
    with open(out/'history_native.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=hist[0].keys());w.writeheader();w.writerows(hist)
    dump(out/'pressure_full.json',rows)
def summary(hist,rows):
    if len(rows)<3:return {}
    t=np.array([v['t'] for v in rows]);assert all(np.diff(t)>0)
    co=rows[::2];co=co if co[-1]['t']==rows[-1]['t'] else co+[rows[-1]]
    vals={k:d.integ(x,m) for k,(x,m) in {'fine_simpson':(rows,'simpson'),'coarse_simpson':(co,'simpson'),'fine_trapezoid':(rows,'trapezoid')}.items()}
    ds=rows[-1]['w']*rows[-1]['S_h']-rows[0]['w']*rows[0]['S_h']; L=math.log1p(math.log(rows[-1]['M']/Z0))
    for v in vals.values():
        v['expected_Rsharp']=ds+v['D3h']-v['GalCorr']-v['adv_def']-v['visc_def']
        v['closure_accounted']=v['Rsharp']-v['expected_Rsharp']
        v['R_over_loglog']=v['Rsharp']/L if L>0 else None
        v['endpoint_R_over_loglog']=v['expected_Rsharp']/L if L>0 else None
    f=vals['fine_simpson'];c=vals['coarse_simpson'];keys=['P','B_mem','Rsharp','D3h','GalCorr']
    err=max(abs(f[k]-c[k])/max(1.,abs(f[k])) for k in keys)
    clos=abs(f['closure_accounted'])/max(1.,abs(f['expected_Rsharp']))
    ix=[i for i,x in enumerate(hist) if float(x['record'])>=2*Z0]
    clocks={'prefix':d.clock_metrics(hist)}
    if ix:
        clocks['complete_first']=d.clock_metrics(hist,0,ix[0])
        if ix[0]<len(hist)-1:clocks['partial_second']=d.clock_metrics(hist,ix[0],len(hist)-1)
        clocks['complete_record_tails']=d.finite_tails([clocks['complete_first']])
    return dict(n_fine=len(rows),L=L,delta_weighted_S=ds,summaries=vals,nested_error=err,closure_relative=clos,gate=err<GATE_SIGNED and clos<GATE_SIGNED,clocks=clocks,first_record_count=int(bool(ix)))
def run(lane,stage,out,root,wall):
    N,dt,stride=LANES[lane];g=old.Grid(N);diag=d.Diagnostic(g);out.mkdir(parents=True,exist_ok=True)
    tstart=time.monotonic();tail=CFL=0.;cross=None;failure=None
    if stage=='reference':
        u=g.field();t=0.;hist=[];rows=[];bound=TREF
        U,Z,A,_,_=g.metrics(u);assert abs(U-old.U0)<1e-12 and abs(Z-Z0)<1e-10
    else:
        pre=root/('high-reference-'+lane);mat=read(root/'high-reference-matched'/'match.json')
        assert mat['gate'] is True
        status=read(pre/'status.json');assert status['reached']
        assert digest(pre/'history_native.csv')==status['history_file_sha256'] and digest(pre/'pressure_full.json')==status['pressure_file_sha256']
        with open(pre/'history_native.csv') as f:
            hist=[{k:(v if k=='sha' else float(v)) for k,v in x.items()} for x in csv.DictReader(f)]
        rows=read(pre/'pressure_full.json');cross=status['crossing']
        check=np.load(pre/'checkpoint.npz');assert old.digest(check['u'])==str(check['sha'])==hist[-1]['sha']
        assert np.array_equal(check['k'],g.kflat) and int(check['N'])==N and float(check['nu'])==NU
        u=g.loadflat(check['u']);t=float(check['t']);assert abs(t-TREF)<1e-13
        tail=status['cumulative_tail'];CFL=status['cumulative_CFL'];bound=TPILOT
        assert abs(rows[-1]['t']-t)<1e-13 and rows[-1]['sha']==hist[-1]['sha']
    def append(v,t,h,force=False):
        U,Z,A,tl,_=g.metrics(v);prev=hist[-1] if hist else None;M=max(float(prev['record']),Z) if prev else Z
        pos=float(prev['positive_log_variation'])+max(0.,math.log(Z/float(prev['Z']))) if prev else 0.
        rec=dict(t=t,h=h,U=U,Z=Z,A=A,tail=tl,record=M,record_increment=M-float(prev['record']) if prev else 0.,positive_log_variation=pos,sha=old.digest(g.sparse(v)))
        hist.append(rec);i=len(hist)-1
        if force or i%stride==0:
            rows.append(diag.calc(v,rec,i))
    if not hist:append(u,t,0.,True)
    try:
        while t<bound-1e-14:
            if time.monotonic()-tstart>60*wall:failure='wall guard';break
            h=min(dt,bound-t);v,tl,cf=g.step(u,h)
            znew=g.metrics(v)[1]
            if cross is None and znew>=2*Z0:
                lo=0.;hi=h;vhi=v;zlo=float(hist[-1]['Z']);zhi=znew
                for _ in range(24):
                    mid=(lo+hi)/2;vm,tm,cm=g.step(u,mid);zm=g.metrics(vm)[1]
                    tail=max(tail,tm);CFL=max(CFL,cm)
                    if zm<2*Z0:lo=mid;zlo=zm
                    else:hi=mid;vhi=vm;zhi=zm
                    if hi-lo<1e-11:break
                cross=dict(left=t+lo,right=t+hi,Zleft=zlo,Zright=zhi)
                h=hi;v=vhi
                old.save(out,'first_crossing.npz',g,v,t+h)
                force=True
            else:force=False
            t+=h;u=v;tail=max(tail,tl);CFL=max(CFL,cf)
            append(u,t,h,force or abs(t-bound)<1e-13)
            if len(hist)%250==0:print('HIGH_PILOT_PROGRESS',lane,stage,len(hist),t,hist[-1]['Z'],tail,CFL,flush=True)
    except RuntimeError as err:failure=str(err)
    if rows[-1]['sha']!=hist[-1]['sha']:rows.append(diag.calc(u,hist[-1],len(hist)-1))
    old.save(out,'checkpoint.npz',g,u,t);savehist(out,hist,rows)
    result=dict(lane=lane,stage=stage,t=t,N=N,dt=dt,h0=H0,record=hist[-1]['record'],Z_initial=hist[0]['Z'],Z_terminal=hist[-1]['Z'],initial_sha=hist[0]['sha'],terminal_sha=hist[-1]['sha'],cumulative_tail=tail,cumulative_CFL=CFL,history_file_sha256=digest(out/'history_native.csv'),pressure_file_sha256=digest(out/'pressure_full.json'),crossing=cross,reached=failure is None and abs(t-bound)<1e-13,failure=failure,ledger=summary(hist,rows))
    dump(out/'status.json',result)
    print('HIGH_PILOT_STATUS',json.dumps(result),flush=True)
def match(stage,root,out):
    out.mkdir(parents=True,exist_ok=True);lanes={};missing=[]
    for lane in LANES:
        f=root/('high-'+stage+'-'+lane)/'status.json'
        if not f.exists():missing.append(lane);continue
        lanes[lane]=read(f)
    gate=not missing and all(x['reached'] and x['ledger'].get('gate',False) and x['cumulative_tail']<=old.TAIL and x['cumulative_CFL']<=old.CFL for x in lanes.values())
    pairs={}
    if not missing and all((root/('high-'+stage+'-'+n)/'checkpoint.npz').exists() for n in LANES):
        f=lambda n:root/('high-'+stage+'-'+n)/'checkpoint.npz'
        a=lanes['N384-primary']['ledger'].get('summaries',{}).get('fine_simpson',{})
        for n in ('N384-half','N416-spatial'):
            h=d.compare_h2(f('N384-primary'),f(n));b=lanes[n]['ledger'].get('summaries',{}).get('fine_simpson',{})
            err=max(abs(a[k]-b[k])/max(1.,abs(b[k])) for k in ('P','B_mem','Rsharp','D3h','GalCorr')) if a and b else None
            q=h<GATE_H2 and err is not None and err<GATE_SIGNED
            pairs[n]=dict(H2=h,signed_relative=err,gate=q);gate=gate and q
        if stage=='reference' and gate:
            for n in LANES:
                z,_,_,hist=d.getzip(REF[n]);ref=out/(n+'-old-reference.npz');ref.write_bytes(z.read('terminal.npz'))
                h=d.compare_h2(f(n),ref);u=lanes[n]['ledger']['summaries']['fine_simpson']
                err=max(abs(u[k]-v)/max(1.,abs(v)) for k,v in [('P',REF_P),('B_mem',REF_B),('Rsharp',REF_R)])
                q=h<GATE_H2 and err<GATE_SIGNED
                pairs[n+'-old-reference']=dict(H2=h,signed_relative=err,gate=q);gate=gate and q
                ref.unlink()
    res=dict(stage=stage,scope='Finite periodic Galerkin native numerical checkpoint; no R3 certificate or full second record; no further continuation authorized',gate=gate,missing=missing,pairs=pairs,lanes=lanes)
    if stage=='pilot':res['eligible_for_review_only']=gate
    dump(out/'match.json',res);print('HIGH_MATCH',json.dumps(res),flush=True)
def main():
    p=argparse.ArgumentParser();p.add_argument('action',choices=['run','match']);p.add_argument('--stage',choices=['reference','pilot'],required=True);p.add_argument('--lane',choices=LANES);p.add_argument('--root',type=pathlib.Path,default=pathlib.Path('inputs'));p.add_argument('--out',type=pathlib.Path,default=pathlib.Path('result'));p.add_argument('--wall',type=float,default=75);a=p.parse_args()
    if a.action=='run':run(a.lane,a.stage,a.out,a.root,a.wall)
    else:match(a.stage,a.root,a.out)
if __name__=='__main__':main()
