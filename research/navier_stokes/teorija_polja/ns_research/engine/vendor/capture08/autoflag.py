"""CAPTURE08: passive online flag discovery, not a singularity oracle."""
import argparse, importlib.util, json, math
from collections import deque
from pathlib import Path
import numpy as np

def load_base():
    p=Path(__file__).resolve().parents[1]/'capture06'/'capture.py'
    s=importlib.util.spec_from_file_location('capture06',p)
    m=importlib.util.module_from_spec(s); s.loader.exec_module(m); return m

def clean(d):
    return {k:float(v) if np.isfinite(v) else None for k,v in d.items()}

class Capture:
    def __init__(self,out,window=24,post=12,max_snapshots=64):
        self.out=Path(out); self.out.mkdir(parents=True,exist_ok=True)
        self.window=window; self.post=post; self.max_snapshots=max_snapshots
        self.history=deque(maxlen=window); self.changes=deque(maxlen=window)
        self.prev=None; self.prev_field=None; self.active=set()
        self.pending=[]; self.count=0; self.om_record=0.; self.next_record=None
        self.dose=0.; self.last_field=None; self.last_row=None
        self.log=(self.out/'events.jsonl').open('w',buffering=1)
        self.samples=(self.out/'stream.jsonl').open('w',buffering=1)

    def write(self,kind,**data):
        self.log.write(json.dumps(dict(kind=kind,**data),allow_nan=False)+'\n')

    def observe(self,row,a,u,w,sw,lap,k,mask,q,dt,nu):
        r=dict(row)
        norm=np.sqrt(np.sum(w*w,axis=0)); idx=np.unravel_index(np.argmax(norm),norm.shape)
        v=w[(slice(None),)+idx]; stretch=float(v@sw[(slice(None),)+idx])
        diff=float(nu*(v@lap[(slice(None),)+idx]))
        peak=float(norm[idx]); m=np.sum(abs(a)**2,axis=0)
        edge=mask & (np.max(abs(k),axis=0)>=.8*np.max(abs(k[:,mask])))
        wz=q*m
        r.update(local_stretch=stretch,local_visc=diff,local_net=stretch+diff,
                 peak_log_rate=(stretch+diff)/max(peak**2,1e-300),
                 peak_stretch_rate=stretch/max(peak**2,1e-300),
                 peak_diff_rate=diff/max(peak**2,1e-300),
                 peak_x=idx[0],peak_y=idx[1],peak_z=idx[2],
                 peak_volume_fraction=float(np.mean(norm>=.5*peak)) if peak>0 else 0.,
                 tail_enstrophy=float(wz[edge].sum()/max(wz.sum(),1e-300)),
                 cfl_adv=float(dt*np.max(np.sum(abs(u),axis=0))*u.shape[-1]/(2*np.pi)),
                 cfl_visc=float(dt*nu*np.max(q[mask])))
        if self.prev is not None:
            e_loss=r['E']-self.prev['E']+nu*(r['t']-self.prev['t'])*(r['Z']+self.prev['Z'])
            r['energy_step_residual']=abs(e_loss)/max(abs(self.prev['E']),1e-300)
        else: r['energy_step_residual']=0.
        self.ingest(r,a)

    def ingest(self,r,a=None):
        # Causal baseline excludes the current sample. Missing/nonfinite fields are not imputed.
        finite=all(np.isfinite(v) for v in r.values())
        r=clean(r); self.last_row=r
        if a is not None and np.isfinite(a).all(): self.last_field=a.copy()
        p=self.prev; om=r.get('omega_max'); t=r.get('t')
        if not finite or t is None or om is None or om<0:
            self.write('NUMERICAL_INVALID',sample=r)
            raise FloatingPointError('nonfinite CAPTURE sample')
        if p is not None and t<=p['t']: raise ValueError('nonmonotonic time')
        if p is not None: self.dose+=(t-p['t'])*(om+p['omega_max'])/2
        r['BKM_online']=self.dose
        self.samples.write(json.dumps(r,allow_nan=False)+'\n')
        flags=set(); scores={}
        if r.get('tail_enstrophy',0.)>.05: flags.add('TAIL_WARNING')
        if r.get('cfl_adv',0.)>.5 or r.get('cfl_visc',0.)>2.: flags.add('STEP_WARNING')
        if r.get('energy_step_residual',0.)>1e-5: flags.add('ENERGY_LEDGER_WARNING')
        if r.get('projected_Pdot_residual') is not None and abs(r['projected_Pdot_residual'])>1e-8*(1+abs(r.get('Pdot',0.))): flags.add('RHS_LEDGER_WARNING')
        if self.next_record is None and om>0: self.next_record=om*2**.25
        if self.next_record is not None and om>=self.next_record:
            flags.add('OMEGA_RECORD')
            while om>=self.next_record: self.next_record*=2**.25
        if r.get('C',0.)>0 and r.get('A',0.)>0: flags.add('GLOBAL_GROWTH_ACCELERATION')
        if r.get('peak_log_rate',0.)>0: flags.add('LOCAL_NET_GROWTH')
        if p is not None:
            if p.get('C',0.)>0>=r.get('C',0.): flags.add('GLOBAL_REVERSAL')
            if p.get('peak_log_rate',0.)>0>=r.get('peak_log_rate',0.): flags.add('PEAK_REVERSAL')
            if p.get('C',0.)<=0<r.get('C',0.): flags.add('GLOBAL_GROWTH_ONSET')
            if p.get('Htau',0.)<=0<r.get('Htau',0.) and r.get('H',0.)>0: flags.add('H_SOURCE_ONSET')
            # Discover changes in any scalar diagnostic, including new observer fields.
            # Exclude coordinates, cumulative integrals and bookkeeping residuals.
            excluded={'t','tau','F','F_positive','F_log','BKM_sample_integral','BKM_online','peak_x','peak_y','peak_z'}
            delta={key:(val-p[key])/(t-p['t']) for key,val in r.items()
                   if key not in excluded and key in p and not any(s in key.lower() for s in ('error','residual','div'))}
            if len(self.changes)>=8:
                for key,d in delta.items():
                    ds=[x[key] for x in self.changes if key in x]
                    if len(ds)<8: continue
                    center=float(np.median(ds)); mad=float(np.median(np.abs(np.array(ds)-center)))
                    scale=max(1.4826*mad,.05*max(abs(center),float(np.median(np.abs(ds)))),1e-10)
                    score=abs(d-center)/scale
                    if score>=8 and abs(d-center)>1e-9: scores[key]=score
            self.changes.append(delta)
        if scores:
            flags.add('UNEXPECTED_CHANGE')
            flags.update('ANOMALY:'+key for key in scores)
        # A critical candidate is a sampled conjunction, not a mathematical implication.
        if len(self.history)>=7:
            block=list(self.history)[-7:]+[r]
            if all(x.get('peak_log_rate',0.)>0 for x in block) and all(y['omega_max']>x['omega_max'] for x,y in zip(block,block[1:])) and block[-1]['omega_max']>1.1*block[0]['omega_max']:
                flags.add('PERSISTENT_PEAK_GROWTH')
        numerical=any(s.endswith('WARNING') for s in flags)
        # Every rising edge is logged. Discrete record flags are never suppressed.
        new=(flags-self.active)|(flags&{'OMEGA_RECORD','GLOBAL_REVERSAL','PEAK_REVERSAL','GLOBAL_GROWTH_ONSET','H_SOURCE_ONSET'})
        if new:
            eid=self.count; self.count+=1
            tag='NUMERICAL_CHECK_REQUIRED' if numerical else ('GROWTH_CANDIDATE' if 'PERSISTENT_PEAK_GROWTH' in flags else 'DYNAMICAL_EVENT')
            ranked=sorted(scores.items(),key=lambda x:-x[1])[:12]
            snap=None
            if a is not None and eid<self.max_snapshots:
                snap=f'event_{eid:05d}.npz'
                data={'a':a,'t':t}
                if self.prev_field is not None: data.update(previous_a=self.prev_field,previous_t=p['t'])
                np.savez_compressed(self.out/snap,**data)
            self.write('EVENT',id=eid,t=t,flags=sorted(flags),new_flags=sorted(new),classification=tag,
                       anomaly_rank=ranked,snapshot=snap,before=list(self.history),sample=r)
            self.pending.append([eid,self.post,[]])
        for item in self.pending[:]:
            if item[0]==self.count-1 and new: continue
            item[2].append(r); item[1]-=1
            if item[1]<=0:
                self.write('AFTER',id=item[0],samples=item[2],complete=True); self.pending.remove(item)
        self.active=flags; self.history.append(r); self.prev=r
        if a is not None: self.prev_field=a.copy()
        self.om_record=max(self.om_record,om)

    def close(self,error=None):
        if error is not None:
            self.write('RUN_FAILURE',error=str(error),last_sample=self.last_row)
            if self.last_field is not None: np.savez_compressed(self.out/'last_finite_field.npz',a=self.last_field)
        for eid,_,rows in self.pending: self.write('AFTER',id=eid,samples=rows,complete=False)
        self.write('END',events=self.count,bkm_sample=self.dose,omega_max=self.om_record,
                   status='RESEARCH_ONLY',error=None if error is None else str(error))
        self.log.close(); self.samples.close()

def selftest(out):
    c=Capture(out,window=12,post=3)
    for i in range(24):
        om=1. if i<12 else 1.+.2*(i-11)
        c.ingest(dict(t=i*.1,omega_max=om,E=.5,Z=om**2,C=0. if i<12 else 1.,
                      A=1. if i==12 else 0.,peak_log_rate=0. if i<12 else 1.,
                      tail_enstrophy=.1 if i==18 else .001,novel_metric=0. if i<12 else 4.))
    c.close()
    ev=[json.loads(s) for s in (Path(out)/'events.jsonl').read_text().splitlines()]
    flags={f for e in ev for f in e.get('flags',[])}
    assert {'UNEXPECTED_CHANGE','OMEGA_RECORD','TAIL_WARNING','PERSISTENT_PEAK_GROWTH'}<=flags
    assert any('novel_metric' in dict(e.get('anomaly_rank',[])) for e in ev)
    assert any(e['kind']=='AFTER' and e['complete'] for e in ev)
    print('PASS synthetic event, unknown metric, tail warning, post-window')

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--n',type=int,default=24); p.add_argument('--nu',type=float,default=.02)
    p.add_argument('--dt',type=float,default=.005); p.add_argument('--T',type=float,default=.5)
    p.add_argument('--case',choices=['tg','random','mixed','recovery','shear','beltrami'],default='tg')
    p.add_argument('--seed',type=int,default=17); p.add_argument('--amplitude',type=float,default=1.)
    p.add_argument('--out',type=Path,default=Path('capture08-out'))
    p.add_argument('--selftest',action='store_true'); a=p.parse_args()
    if a.selftest: selftest(a.out); return
    c=Capture(a.out); err=None
    try: load_base().run(a.n,a.nu,a.case,a.dt,a.T,a.out,a.seed,a.amplitude,observer=c.observe)
    except BaseException as e: err=e; raise
    finally: c.close(err)
if __name__=='__main__': main()
