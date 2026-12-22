"""Wave-resolved observer for existing CAPTURE/RICCATI; sampled, not validated PDE."""
import argparse,csv,json,math,sys
from fractions import Fraction as F
from pathlib import Path
import numpy as np
import active_g_audit as active
import jplus_riccati01 as ric

HERE=Path(__file__).resolve().parent

def emit(path,data):
    msg=json.dumps(data,allow_nan=False)
    path.write_text(msg+"\n");print("JPLUS_WAVE_DECAY01",msg,flush=True)

def read_rows(p):
    with p.open() as f:return [{k:float(v) for k,v in x.items()} for x in csv.DictReader(f)]

def capture(out,spec):
    sys.path.insert(0,str(HERE/'engine'))
    import capture_run as cap
    import scale_budget
    orig=scale_budget.ScaleCapture
    geometry=[]
    class WaveObserver(orig):
        def observe(self,row,a,u,w,sw,lap,k,mask,q,dt,nu):
            super().observe(row,a,u,w,sw,lap,k,mask,q,dt,nu)
            w2=np.sum(w*w,axis=0)
            geometry.append((float(np.mean(w2*w2)/np.mean(w2)**2),float(row['geom_D']/row['D'])))
    scale_budget.ScaleCapture=WaveObserver
    try:quality=cap.compute(out/'trajectory',spec)
    finally:scale_budget.ScaleCapture=orig
    folder=out/'trajectory'
    assert len(geometry)==spec['steps']+1
    with (out/'geometry.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['K','directional_D_share']);w.writerows(geometry)
    return folder,quality,np.array(geometry)

def wave_audit(out,folder,spec,geometry,quality):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    rows=read_rows(folder/'history.csv');nu=float(F(spec['nu']))
    scales=[json.loads(l) for l in (folder/'scale_stream.jsonl').read_text().splitlines()]
    assert len(rows)==len(scales)==len(geometry)==spec['steps']+1
    t=np.array([r['t'] for r in rows]);tau=np.array([r['tau'] for r in rows]);Z=np.array([r['Z'] for r in rows])
    assert abs(t[-1]-spec['T'])<1e-8
    q=2*np.array([r['H'] for r in rows]);g=2*np.array([r['G'] for r in rows])
    energy=np.array([r['E'] for r in rows]);tail=np.array([s['tail_Z'] for s in scales])
    warn=np.array([s['warning'] for s in scales]);K,geom=geometry.T
    result,trace=ric.riccati(rows,nu)
    with (out/'riccati.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['t','tau','Z','B','nuP','H','Q','G','Bprime','nuPprime']);w.writerows(trace)
    # Use identical Q crossings / clock quadrature as the shared Riccati audit.
    positive=np.flatnonzero(q>0)
    groups=np.split(positive,np.flatnonzero(np.diff(positive)>1)+1) if len(positive) else []
    waves=[];parts_rows=[];shell_rows=[]
    def interp(arr,lo,hi):
        m=(t>lo)&(t<hi);tt=np.r_[lo,t[m],hi]
        return tt,np.interp(tt,t,arr)
    def integ(arr,lo,hi):
        ts,ys=interp(arr,lo,hi);return float(np.trapezoid(ys,ts))
    for group in groups:
        a,b=int(group[0]),int(group[-1]);l=max(0,a-1);r=min(len(q)-1,b+1)
        if l==r:raise ValueError("unsampled wave")
        lo=t[a] if a==0 else t[l]+(t[a]-t[l])*(-q[l])/(q[a]-q[l])
        hi=t[b] if b==len(q)-1 else t[b]+(t[r]-t[b])*q[b]/(q[b]-q[r])
        # Include nonpositive endpoint samples so the existing audit clips
        # crossing intervals itself; no invented intermediate fields.
        au,_=active.audit(rows[l:r+1],nu)
        index=len(waves)+1
        zt,zv=interp(Z,lo,hi);_,qv=interp(q,lo,hi);_,kv=interp(K,lo,hi)
        _,tv=interp(tail,lo,hi);_,gv=interp(geom,lo,hi)
        Tclock=float(np.interp(hi,t,tau)-np.interp(lo,t,tau))
        J=float(au['J_plus']);Jprev=waves[-1]['delta_J'] if waves else None
        e0=float(np.interp(lo,t,energy));e1=float(np.interp(hi,t,energy))
        closed=bool(b<len(q)-1);starts_at_boundary=bool(a>0 or q[0]==0)
        wave=dict(wave=index,t_start=float(lo),t_end=float(hi),duration=float(hi-lo),
            clock=Tclock,energy_spent=float(e0-e1),energy_clock_residual=float(abs(e0-e1-2*nu*Tclock)),
            Z_start=float(zv[0]),Z_peak=float(max(zv)),Z_end=float(zv[-1]),
            Q_peak=float(max(qv)),Q_rms_clock=float(math.sqrt(J/Tclock)) if Tclock>0 else None,
            K_peak=float(max(kv)),directional_D_share_peak=float(max(gv)),tail_max=float(max(tv)),
            warning_samples=int(np.sum(warn[l:r+1])),delta_J=J,
            signed_G=float(2*au['signed_G_active']),positive_G=float(2*au['positive_G_active']),
            negative_G=float(2*au['negative_G_active']),closed=closed,starts_at_boundary=starts_at_boundary,
            rho_from_previous=float(J/Jprev) if Jprev and waves[-1]['closed'] else None,
            rho_is_complete_pair=bool(Jprev and waves[-1]['closed'] and closed),
            clock_ratio_from_previous=float(Tclock/waves[-1]['clock']) if waves and waves[-1]['clock']>0 else None,
            rms_Q_squared_ratio_from_previous=float((J/Tclock)/(Jprev/waves[-1]['clock'])) if Jprev and Tclock>0 and waves[-1]['clock']>0 else None)
        waves.append(wave)
        for key,value in au['signed_components'].items():
            parts_rows.append(dict(wave=index,component=key,signed=2*value,
                 positive=2*au['positive_components'][key],negative=2*au['negative_components'][key]))
        for band in scales[0]['bands']:
            for key in ('Pi','D','net','PiZ','DZ','netZ'):
                xs=np.array([s['bands'][band][key] for s in scales])
                shell_rows.append(dict(wave=index,band=band,term=key,signed_time_integral=integ(xs,lo,hi)))
    total=sum(x['delta_J'] for x in waves)
    assert abs(total-result['J_plus'])<1e-8*(1+total)
    for x in waves:x['J_share']=x['delta_J']/total if total else 0.
    def table(name,table,fields):
        with (out/name).open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(table)
    table('waves.csv',waves,list(waves[0]) if waves else ['wave'])
    table('wave_components.csv',parts_rows,['wave','component','signed','positive','negative'])
    table('wave_shells.csv',shell_rows,['wave','band','term','signed_time_integral'])
    # Compare complete episodes only; open last wave is a lower estimate.
    ratios=[x['rho_from_previous'] for x in waves if x['rho_is_complete_pair']]
    # Direct table/Galerkin ledger verification, not a temporal error certificate.
    report=dict(scope="SAMPLED_GALERKIN_ONLY",spec=spec,quality=quality,
        J_plus=total,waves=waves,completed_waves=sum(x['closed'] for x in waves),
        open_last=bool(waves and not waves[-1]['closed']),
        max_complete_rho=max(ratios,default=None),complete_rho_gt1=sum(x>1 for x in ratios),
        tail_max=float(max(tail)),max_cfl_adv=float(max(s['cfl_adv'] for s in scales)),max_cfl_visc=float(max(s['cfl_visc'] for s in scales)),
        tail_final=float(tail[-1]),warning_samples=int(sum(warn)),
        riccati_identity_residual=result['identity_residual'],wave_J_sum_error=float(abs(total-result['J_plus'])),
        eps_ledger=result['eps_ledger'],clock_used=float(tau[-1]-tau[0]),clock_budget=float(energy[0]/(2*nu)),
        universal_sum_bound="OPEN",note="Shell bands are cumulative |k|≥k0, not disjoint; geometry is a dissipation proxy, not causal proof. Pairs need matched endpoints and spatial/temporal resolution.")
    fig,ax=plt.subplots(4,1,figsize=(10,11),sharex=True)
    ax[0].plot(t,Z,label='Z');ax[0].legend()
    ax[1].plot(t,q,label='Q');ax[1].axhline(0,color='k',lw=.6);ax[1].legend()
    ax[2].plot(t,tail,label='spectral tail');ax[2].axhline(.05,color='r',lw=.7);ax[2].legend()
    ax[3].plot(t,K,label='flatness K');ax[3].plot(t,geom,label='directional dissipation share');ax[3].legend();ax[3].set_xlabel('t')
    for w in waves:
        for x in ax:x.axvspan(w['t_start'],w['t_end'],color='orange',alpha=.13)
    fig.tight_layout();fig.savefig(out/'trajectory.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4))
    if waves:
        ax.bar([x['wave'] for x in waves],[x['delta_J'] for x in waves])
        ax.set_yscale('log')
    ax.set_xlabel('episode');ax.set_ylabel('ΔJ+');fig.tight_layout();fig.savefig(out/'wave-costs.png',dpi=150);plt.close(fig)
    fig,ax=plt.subplots(figsize=(10,4))
    if parts_rows:
        keys=sorted({x['component'] for x in parts_rows});npos=np.arange(len(keys))
        sums=[sum(x['signed'] for x in parts_rows if x['component']==k) for k in keys]
        ax.bar(npos,sums);ax.set_xticks(npos,keys,rotation=70,ha='right',fontsize=7)
    ax.axhline(0,color='k',lw=.8);ax.set_ylabel('signed active G*');fig.tight_layout();fig.savefig(out/'signed-components.png',dpi=150);plt.close(fig)
    emit(out/'wave-summary.json',report)

def exact_controls(out):
    # Polynomial smooth-enough (C1) pulses on disjoint clock intervals.
    # q(s)=16 a s²(1-s)² gives integral q² = (128/315) a² w.
    from math import factorial
    c=F(256*factorial(4)**2,factorial(9));assert c==F(128,315)
    rows=[]
    for n in range(1,13):
        w=F(1,2**(3*n));a=F(2**(2*n));j=c*a*a*w
        # G*=Q'+2Q² and endpoints zero => ∫G*=2J exactly.
        rows.append(dict(n=n,width=str(w),height=str(a),J=str(j),signed_G=str(2*j)))
    assert all(F(b['J'])==2*F(a['J']) for a,b in zip(rows,rows[1:]))
    # Contrast: summable positive sequence with no uniform ratio<1.
    summable=[F(1,n*n) for n in range(1,13)]
    assert sum(summable)<2
    emit(out/'exact-wave-obligations.json',dict(scope="SCALAR_IDENTITY_COUNTERMODEL_NOT_NS",pulse_rows=rows,
        clock_infinite_sum=str(F(1,7)),J_infinite_sum="DIVERGES",
        contrast="1/n² is summable although ratio tends to 1",
        consequence="Finite clock and Riccati identity alone do not prove wave decay. Need PDE control of signed source/weighted Q² clock."))

def shell_riccati_compat(out,source):
    """Reuse pinned SHELL-INVARIANT03 functions without rerunning its 129-step sweep."""
    import ast
    from copy import deepcopy
    from collections import defaultdict
    root=HERE.parents[3]
    sys.path.insert(0,str(root/'research/challenges'))
    import irs22_continuous_bridge as bridge
    ns=bridge.ns; h=bridge.h
    tree=ast.parse(source.read_text())
    functions=[x for x in tree.body if isinstance(x,ast.FunctionDef) and x.name in ('budget','derivative')]
    if len(functions)!=2:raise ValueError("SHELL API changed; audit required")
    domain={'ns':ns,'Q':F,'defaultdict':defaultdict}
    exec(compile(ast.Module(body=functions,type_ignores=[]),str(source),'exec'),domain)
    tasks=json.loads((root/'research/challenges/DRNAS_IRS_18_ADAPTIVE_SPECTRUM.json').read_text())['task']['tasks']
    exact=[]
    for a in (F(3,4),F(1),F(2)):
        task=deepcopy(tasks[0])
        for mode in task['modes']:mode['amplitude']=[str(F(x)*a) for x in mode['amplitude']]
        _,_,w=ns.parse(task);state=ns.initial(w)
        for i in range(5):
            z=sum(ns.dot(k,k)*ns.dot(v,v) for (k,ph),v in state.items())/2
            d=domain['derivative'](state);shells=domain['budget'](state)
            B,D,Bp,Dp=map(F,(d['P'],d['D'],d['Pprime'],d['Dprime']))
            assert B==F(shells['P']) and D==F(shells['D']) and F(shells['Z_rate'])==B-D
            H=B-D;q=H/z**2;g=(Bp-Dp)/z**3
            qprime=g-2*q*q
            assert qprime==((Bp-Dp)*z-2*H*H)/z**4
            exact.append(dict(scale=str(a),t=str(F(i,256)),Z=str(z),H=str(H),Q=str(q),G=str(g),Qprime=str(qprime)))
            if i<4:
                ref,defect=h.renewal_recipe(state,4,32);state,jump=h.renewal_endpoint(ref,F(1,256),32)
    emit(out/'shell-riccati-compat.json',dict(scope="EXACT_REFERENCE_SNAPSHOT_IDENTITIES_NOT_TRAJECTORY",source="SHELL-INVARIANT03 pinned derivative and budget",rows=exact,
        note="SHELL-RICCATI04 adapter: not a certified trajectory; original separate branch unavailable at campaign preparation. No rerun of previous 129-step sweep."))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--out',required=True,type=Path);p.add_argument('--spec');p.add_argument('--exact',action='store_true');p.add_argument('--shell-source',type=Path);p.add_argument('--replay-capture',type=Path)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.exact:
        exact_controls(a.out)
        if a.shell_source:shell_riccati_compat(a.out,a.shell_source)
    elif a.replay_capture:
        folder=a.replay_capture/'trajectory'
        spec=json.loads((folder/'spec.json').read_text());source=json.loads((a.replay_capture/'result.json').read_text())
        geo=np.genfromtxt(a.replay_capture/'entry-trace.csv',delimiter=',',names=True,usecols=(8,9),dtype=float)
        geometry=np.column_stack((geo['K'],geo['directional_dissipation_share']))
        wave_audit(a.out,folder,spec,geometry,dict(status=source['quality'],replay=True))
    else:
        spec=json.loads(a.spec);folder,quality,geometry=capture(a.out,spec);wave_audit(a.out,folder,spec,geometry,quality)
