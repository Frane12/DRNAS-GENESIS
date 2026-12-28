#!/usr/bin/env python3
"""Frozen finite mixed experiment extension. No new fields or fit; fail closed."""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np
from scipy.integrate import trapezoid
from tao_table1_discrimination import Solver
H0=.0010416388093293931
GATE=1e-6
def embed(a,N):
    n=a.shape[-1]
    if n==N:return a
    assert (N-n)%2==0 and N>=n
    p=(N-n)//2
    return np.fft.ifftshift(np.pad(np.fft.fftshift(a,axes=(-3,-2,-1)),((0,0),(p,p),(p,p),(p,p))),axes=(-3,-2,-1))
def h2(u,v,s):
    u=embed(u,s.N)
    return math.sqrt(s.inner(u-v,u-v,(1+s.l)**2)/s.inner(v,v,(1+s.l)**2))
def advance(lane,T):
    s,u,a,dt,model=lane
    for j in range(len(a),round(T/dt)+1):
        u=s.step(u,dt,model)
        a.append(s.diag(u,a[-1]['M'],a[0]['Z'],H0,j*dt,model))
    return s,u,a,dt,model
def summary(lane):
    s,u,a,dt,model=lane
    t=np.array([r['t'] for r in a]);lm=np.log([r['M']/a[0]['Z'] for r in a])
    q=lambda key:float(trapezoid([r['w']*r[key] for r in a],x=t))
    BM=float(trapezoid([r['memcoeff'] for r in a],x=lm));R=q('P')-BM;Delta=a[-1]['w']*a[-1]['S']-a[0]['w']*a[0]['S']
    QF=q('Fcritical') if model=='TAO' else 0
    RHS=R-q('D3h')+q('GalCorr')+q('viscDef')+QF
    Ec=float(trapezoid([r['Z'] for r in a],x=t));Amax=max(r['A'] for r in a)
    # Records: every crossing bracket is preserved; no interpolation promoted as complete strict stage.
    rec=[];target=2*a[0]['Z']
    for i,r in enumerate(a[1:],1):
        while r['M']>=target:
            rec.append(dict(target=target,left=a[i-1]['t'],right=r['t'],Z_left=a[i-1]['Z'],Z_right=r['Z']))
            target*=2
    r0=a[0];initial=dict(P=r0['P'],viscosity=-r0['D3h'],F=r0['Fcritical'] if model=='TAO' else 0,
        native_nonlinear_correction=r0['GalCorr'],native_viscous_correction=r0['viscDef'])
    initial['sum']=sum(initial.values())
    zprime=r0['C_Z' if model=='TAO' else 'B_Z']-2*s.nu*r0['A']
    initial['record_memory_rate']=-r0['memcoeff']*max(0,zprime/r0['Z'])
    initial['weighted_total']=initial['sum']+initial['record_memory_rate']
    return dict(model=model,N=s.N,dt=dt,T=t[-1],history=a,initial_sha=hashlib.sha256(s.initial().tobytes()).hexdigest(),
      terminal_sha=hashlib.sha256(u.tobytes()).hexdigest(),Rsharp=R,B_mem=BM,P_weighted=q('P'),D3h_weighted=q('D3h'),F_actual_weighted=QF,
      GalCorr_weighted=q('GalCorr'),viscDef_weighted=q('viscDef'),storage_delta=Delta,storage_closure_defect=Delta-RHS,
      energy_closure=a[-1]['U']-a[0]['U']+2*s.nu*Ec,
      complete_record_count=len(rec),record_brackets=rec,record_Z0=a[0]['Z'],record_M=a[-1]['M'],sample_Z_max_ratio=a[-1]['M']/a[0]['Z'],
      prefix_Eclock=Ec,A_initial=a[0]['A'],Amax=Amax,prefix_b0=Ec*a[0]['A']**.75/a[0]['Z']**1.25,prefix_b=Ec*Amax**.75/a[0]['Z']**1.25,
      initial_instantaneous=initial)
def compare(lanes):
    ans={}
    for model in ('NS','TAO'):
        for N in (64,80):
            a=lanes[N,.005,model];b=lanes[N,.0025,model]
            ans[f'{N}_{model}_temporal']=h2(a[1],b[1],b[0])
        for dt in (.005,.0025):
            a=lanes[64,dt,model];b=lanes[80,dt,model]
            ans[f'{dt}_{model}_spatial']=h2(a[1],b[1],b[0])
    return ans
def main():
    archived={}
    # Historical raw file exact scalar history (stored separately, must compare before extending).
    for N,file in [(64,'mixed_N64_full.json'),(80,'mixed_N80_fixed_h0_full.json')]:
        j=json.loads(Path(__file__).with_name(file).read_text())
        for r in j['runs']:archived[N,r['dt'],r['model']]=r
    run(archived)
def run(archived):
    lanes={}
    for N in (64,80):
        for dt in (.005,.0025):
            for model in ('NS','TAO'):
                s=Solver(N,.085,mixed=True,h0=H0);u=s.initial()
                Z0=s.inner(u,u,s.l)
                a=[s.diag(u,Z0,Z0,H0,0.,model)]
                lanes[N,dt,model]=advance((s,u,a,dt,model),.02)
    replay={}
    for key,l in lanes.items():
        prev=archived[key];now=summary(l)
        assert prev['initial_sha']==now['initial_sha']
        assert len(prev['diagnostics'])==len(now['history'])
        maxerr=0.
        for a,b in zip(prev['diagnostics'],now['history']):
            for x in ('t','U','Z','A','M','h','S','D3h','Fcritical','P'):
                maxerr=max(maxerr,abs(a[x]-b[x]))
        replay[str(key)]=maxerr
    initial_field_gate=compare(lanes)
    # Freeze: only one short .02 increment if same finite field replay and H2 gate succeeds.
    # Previous selective nonpolynomial quadrature failed strict spatial matching.
    # A finite extension is always diagnostic, never promoted to continuum or strict signed certificate.
    allowed=max(replay.values())<1e-12 and max(initial_field_gate.values())<GATE
    if allowed:
        for key in list(lanes):lanes[key]=advance(lanes[key],.04)
    result=dict(scope='finite periodic Galerkin replay/short diagnostic only; no long underresolved run; no reset',
      replay_error=replay,initial_field_H2=initial_field_gate,short_extension_allowed=allowed,terminal_field_H2=compare(lanes),runs=[summary(l) for l in lanes.values()])
    print(json.dumps(result,indent=2,allow_nan=False))
if __name__=='__main__':main()
