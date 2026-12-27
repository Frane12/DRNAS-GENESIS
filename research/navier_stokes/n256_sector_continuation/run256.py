"""N256 continuation of the exact archived N192 t=2.8 state.
RK4 stages, split_rhs and CFL policy from the pinned staged engine.
No discarded start-state simulation; original E0/Z0 metadata carried forward.
"""
import argparse,csv,json,math,resource,time
from pathlib import Path
import numpy as np
from scipy import fft
from adaptive import split_rhs,save,atomic_json
from fourier import Grid,avg,dot
from stream_b import diagnostics
from sector import sectors

def spect(g,h):
    mult=np.where((g.k[2]==0)|(g.k[2]==g.n/2),1,2)
    en=np.sum(abs(h)**2,axis=0)*mult
    z=g.k2*en;p=g.k2*z;hi=g.k2>(.8*g.K)**2
    return dict(E=.5*float(en.sum())/g.n**6,Z=.5*float(z.sum())/g.n**6,
                D=g.nu*float(p.sum())/g.n**6,tail_Z=float(z[hi].sum()/z.sum()),tail_D=float(p[hi].sum()/p.sum()))

def eligible(s):
    return all(math.isfinite(s[k]) for k in ('E','Z','D','tail_D','tail_Z')) and s['Z']>0 and s['E']>0 and s['D']>0 and s['tail_D']<=.05 and s['tail_Z']<=.01

def run(a):
    assert a.factor==.5 and a.max_dt==.004 and a.n==256 and a.K==84
    root=Path(a.out);root.mkdir()
    parent=json.loads(Path(a.parent).read_text())
    g=Grid(a.n,.00265,a.K)
    with np.load(a.resume_state,allow_pickle=False) as ck:
        assert int(ck['n'])==a.n and int(ck['m'])==1 and int(ck['K'])==a.K
        assert float(ck['nu'])==g.nu and float(ck['factor'])==a.factor and float(ck['max_dt'])==a.max_dt
        h=ck['h'];t=float(ck['t']);M=float(ck['M']);count=int(ck['step'])
    assert h.shape==(3,g.n,g.n,g.n//2+1) and t<a.T
    z0=spect(g,h);assert eligible(z0)
    assert abs(z0['E']-parent['embedded_E'])<1e-12 and abs(z0['Z']-parent['embedded_Z'])<1e-10
    initstep=count; start=time.monotonic(); first_t=t
    phase=dict(n=a.n,K=a.K,nu=g.nu,m=1,E0=parent['E0'],Z0=parent['Z0'],P0=parent['P0'],D0=parent['D0'],max_dt=a.max_dt,dt_factor=a.factor,
               initial_t=t,initial_step=count,initial_native_checkpoint=a.resume_state,stop_on_tail=True,strict_gate='every accepted RK4 step',
               sample_stride=.08,termination='in_progress',configured_T=a.T)
    atomic_json(root/'run.json',phase)
    def ckpt(path):
        save(path,h=h,nu=g.nu,M=M,t=t,n=a.n,m=1,K=a.K,step=count,factor=a.factor,max_dt=a.max_dt)
    # First anchor* is saved before expensive readout, and never replaced with a rejected field.
    ckpt(root/'latest-eligible-step.npz')
    cadence=.08
    sample=[round(i*cadence,12) for i in range(math.floor(a.T/cadence+1e-10)+1)]
    if not sample or sample[-1]<a.T-1e-12:sample.append(a.T)
    sample=[first_t]+[x for x in sample if x>first_t+2e-14]
    c=0.36;lo=float('inf');hi=0.;vmax=0.
    with (root/'global.csv').open('x') as f0,(root/'signed.csv').open('x') as f1,(root/'sector.csv').open('x') as fs,(root/'steps.csv').open('x') as f2:
        steps=csv.writer(f2);steps.writerow(['step','t','dt','advective_limit','diffusive_limit','vmax_L1','tail_D','tail_Z','eligible'])
        f2.flush()
        for target in sample:
            rejected=False
            while t<target-2e-14:
                k1,vel=split_rhs(g,h,True); adv=c/(max(vel,1e-12)*g.K)
                diff=.5/(g.nu*3*g.K*g.K)
                dt=min(target-t,a.factor*min(a.max_dt,adv,diff))
                k2=split_rhs(g,h+dt/2*k1);k3=split_rhs(g,h+dt/2*k2);k4=split_rhs(g,h+dt*k3)
                h+=dt/6*(k1+2*k2+2*k3+k4);t+=dt;count+=1
                del k1,k2,k3,k4
                s=spect(g,h);M=max(M,s['Z'])
                lo=min(lo,dt);hi=max(hi,dt);vmax=max(vmax,vel)
                ok=eligible(s)
                steps.writerow([count,t,dt,adv,diff,vel,s['tail_D'],s['tail_Z'],ok])
                if not ok:
                    # No tangent/sector diagnosis of rejected state. Preserve prior eligible file.
                    phase.update(termination=('tail_gate' if all(math.isfinite(s[k]) for k in ('E','Z','D','tail_D','tail_Z')) and min(s['E'],s['Z'],s['D'])>0 else 'numerical_or_degenerate_gate'),rejected=dict(t=t,step=count,tail_D=s['tail_D'],tail_Z=s['tail_Z']),
                                 nsteps=count,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024)
                    atomic_json(root/'run.json',phase);f2.flush();rejected=True;break
                if count%a.checkpoint_every==0:
                    ckpt(root/'latest-eligible-step.npz');f2.flush()
            if rejected: break
            t=target;s=spect(g,h);assert eligible(s)
            ckpt(root/'latest-eligible-anchor.npz')
            print('anchor',t,'step',count,'tail',s['tail_D'],flush=True)
            signed=diagnostics(g,h,M,None,t)
            assert max(abs(s[k]-signed[k])/max(1.,abs(s[k])) for k in ('E','Z','D'))<2e-11
            assert abs(s['tail_D']-signed['tail_D'])<2e-11 and abs(s['tail_Z']-signed['tail_Z'])<2e-11
            sec=sectors(g,h,signed['E'],signed['Z'],signed['P'],signed['D'],t)
            r=dict(t=t,E=s['E'],Z=s['Z'],M=M,P=signed['P'],D=s['D'],H=signed['H'],R=signed['R'],tail_D=s['tail_D'],tail_Z=s['tail_Z'],eligible=True,step=count,elapsed=time.monotonic()-start)
            if target==first_t:
                w0=csv.DictWriter(f0,fieldnames=r);w0.writeheader()
                w1=csv.DictWriter(f1,fieldnames=signed);w1.writeheader()
                ws=csv.DictWriter(fs,fieldnames=sec);ws.writeheader()
            w0.writerow(r);w1.writerow(signed);ws.writerow(sec)
            f0.flush();f1.flush();fs.flush();f2.flush()
            phase.update(last=r,nsteps=count,max_dt_used=hi,min_dt=lo if count>initstep else None,
                         peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,termination='in_progress')
            atomic_json(root/'run.json',phase)
        else:
            phase['termination']='horizon'
        atomic_json(root/'run.json',phase)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=256);p.add_argument('--K',type=int,default=84)
    p.add_argument('--T',type=float,required=True);p.add_argument('--factor',type=float,default=.5);p.add_argument('--max-dt',type=float,default=.004)
    p.add_argument('--checkpoint-every',type=int,default=20);p.add_argument('--workers',type=int,default=2)
    p.add_argument('--resume-state',required=True);p.add_argument('--parent',required=True);p.add_argument('--out',required=True)
    a=p.parse_args()
    with fft.set_workers(a.workers):run(a)
