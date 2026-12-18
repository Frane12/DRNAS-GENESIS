"""CAPTURE09: stress campaign and time-based precursor audit, RESEARCH_ONLY."""
import argparse, json, math, sys
from pathlib import Path
from collections import Counter
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'capture08'))
from autoflag import Capture, load_base

class TriggerCapture(Capture):
    def observe(self,row,a,u,w,sw,lap,k,mask,q,dt,nu):
        # The unprojected local continuum identity need not coincide with a
        # truncated Fourier trajectory. Audit the actual projected RHS too.
        fft=lambda x: np.fft.fftn(x,axes=(-3,-2,-1),norm='forward')
        inv=lambda x: np.fft.ifftn(x,axes=(-3,-2,-1),norm='forward').real
        cross=lambda x,y: np.cross(x,y,axisa=0,axisb=0,axisc=0)
        wh=1j*cross(k,a)
        wn=inv(1j*cross(k,fft(cross(u,w))*mask))
        wg=inv(1j*wh[:,None]*k[None])
        mag2=np.sum(w*w,axis=0); idx=np.unravel_index(np.argmax(mag2),mag2.shape)
        v=w[(slice(None),)+idx]; ui=u[(slice(None),)+idx]
        grad=wg[(slice(None),slice(None))+idx]; den=max(float(mag2[idx]),1e-300)
        euler=float(v@(wn[(slice(None),)+idx]+nu*lap[(slice(None),)+idx]))/den
        adv=float(v@(grad@ui))/den
        raw=float(v@(sw[(slice(None),)+idx]+nu*lap[(slice(None),)+idx]))/den
        r=dict(row,peak_projected_eulerian_log_rate=euler,
               peak_projected_material_log_rate=euler+adv,
               peak_projection_gap=euler+adv-raw,peak_advective_log_rate=adv)
        # Net nonlinear energy input into all modes above k0. Positive = feed.
        N=fft(cross(u,w))*mask
        work=np.real(np.sum(np.conj(a)*N,axis=0))
        mass=np.sum(abs(a)**2,axis=0)
        for k0 in (2,4,6,8):
            m=(q>=k0*k0)&mask
            r[f'flux_ge{k0}']=float(work[m].sum())
            r[f'diss_ge{k0}']=float(nu*(q*mass)[m].sum())
            r[f'enstrophy_fraction_ge{k0}']=float((q*mass)[m].sum()/max((q*mass).sum(),1e-300))
        super().observe(r,a,u,w,sw,lap,k,mask,q,dt,nu)

def read_jsonl(path):
    if not path.exists(): return []
    return [json.loads(line) for line in path.read_text().splitlines() if line.strip()]

def audit(out,lead):
    rows=read_jsonl(out/'stream.jsonl'); events=read_jsonl(out/'events.jsonl')
    if not rows: return {'status':'NO_SAMPLES'}
    tt=np.array([r['t'] for r in rows]); om=np.array([r['omega_max'] for r in rows])
    eventlist=[e for e in events if e['kind']=='EVENT']
    counts=Counter(f for e in eventlist for f in e.get('new_flags',[]))
    first={}
    for e in eventlist:
        for f in e.get('new_flags',[]): first.setdefault(f,e['t'])
    warning_mask=np.array([r.get('tail_enstrophy',0)>.05 or r.get('cfl_adv',0)>.5 or r.get('cfl_visc',0)>2 or r.get('energy_step_residual',0)>1e-5 or abs(r.get('projected_Pdot_residual',0))>1e-8*(1+abs(r.get('Pdot',0))) for r in rows])
    keys=('P','D','Pdot','Ddot','C','A','H','G','Htau','Qdot','Ldot','U_stretch','U_transport','U_deform','U_pressure','U_visc','geom_D','peak_stretch_rate','peak_diff_rate','peak_projected_material_log_rate','peak_projection_gap','peak_volume_fraction','flux_ge2','flux_ge4','flux_ge6','flux_ge8','enstrophy_fraction_ge4','enstrophy_fraction_ge8','tail_enstrophy')
    targets=[]
    for i in range(1,len(rows)):
        p,r=rows[i-1],rows[i]
        for key,label in [('C','GLOBAL'),('peak_projected_material_log_rate','PROJECTED_PEAK')]:
            x,y=p.get(key,0),r.get(key,0)
            if x<=0<y or x>0>=y:
                targets.append((i,label+('_ONSET' if y>0 else '_REVERSAL')))
    i_peak=int(np.argmax(om))
    targets.append((i_peak,'OMEGA_MAX_CENSORED' if i_peak==len(rows)-1 else ('OMEGA_INITIAL_MAX' if i_peak==0 else 'OMEGA_MAX_INTERIOR')))
    reports=[]
    for i,label in targets:
        t=tt[i]; lo=int(np.searchsorted(tt,t-lead)); base=int(np.searchsorted(tt,t-2*lead))
        # Physical-time windows; only past observations used for precursor ranking.
        scores=[]
        for key in keys:
            if key not in rows[i] or i-lo<3 or lo-base<3: continue
            v=np.array([r[key] for r in rows[base:i+1]],dtype=float)
            if not np.isfinite(v).all(): continue
            ds=np.diff(v)/np.diff(tt[base:i+1]); a=ds[:lo-base]; b=ds[lo-base:i-base]
            med=float(np.median(a)); spread=max(1.4826*float(np.median(abs(a-med))),.05*float(np.median(abs(a))),1e-10)
            shift=float(np.median(b)-med)
            scores.append({'metric':key,'signed_score':shift/spread})
        scores.sort(key=lambda x:-abs(x['signed_score']))
        prev=[e for e in eventlist if t-lead<=e['t']<t]
        reports.append(dict(event=label,t=float(t),omega=float(om[i]),warning_in_window=bool(warning_mask[lo:i+1].any()),
                            leading_flags=[{'t':e['t'],'flags':e['new_flags']} for e in prev][-8:],
                            precursor_rank=scores[:6],insufficient_history=lo-base<3 or i-lo<3))
    result=dict(status='RESEARCH_ONLY',samples=len(rows),T_observed=float(tt[-1]),
                omega_initial=float(om[0]),omega_max=float(om[i_peak]),omega_peak_t=float(tt[i_peak]),omega_final=float(om[-1]),
                BKM_sample=rows[-1]['BKM_online'],Z_initial=rows[0]['Z'],Z_max=max(r['Z'] for r in rows),
                Z_final=rows[-1]['Z'],max_tail=max(r['tail_enstrophy'] for r in rows),
                max_projection_gap=max(abs(r['peak_projection_gap']) for r in rows),
                warning_samples=int(warning_mask.sum()),first_warning_t=float(tt[np.argmax(warning_mask)]) if warning_mask.any() else None,
                flag_counts=dict(counts),first_flags=first,events=reports,
                note='Precedence not causation. Grid-peak identity, projected gap and resolution must be checked. Finite Galerkin data do not establish singularity.')
    (out/'trigger_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    compact={k:v for k,v in result.items() if k not in ('events','first_flags','flag_counts')}
    compact['first_key_flags']={k:v for k,v in first.items() if not k.startswith('ANOMALY:')}
    compact['event_counts']=dict(Counter(e['event'] for e in reports))
    compact['selected_events']=[{k:v for k,v in e.items() if k!='leading_flags'} for e in reports[:8]]
    print('CAPTURE09_RESULT '+json.dumps(compact,allow_nan=False),flush=True)
    return result

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['tg','mixed','random','recovery','shear','beltrami'],default='tg')
    p.add_argument('--n',type=int,default=24); p.add_argument('--nu',type=float,default=.01)
    p.add_argument('--dt',type=float,default=.004); p.add_argument('--T',type=float,default=2.)
    p.add_argument('--amplitude',type=float,default=2.); p.add_argument('--seed',type=int,default=17)
    p.add_argument('--lead',type=float,default=.12); p.add_argument('--out',type=Path,default=Path('capture09-out'))
    a=p.parse_args()
    c=TriggerCapture(a.out,window=max(24,math.ceil(a.lead/a.dt)),post=max(12,math.ceil(a.lead/a.dt)),max_snapshots=24)
    err=None
    try: load_base().run(a.n,a.nu,a.case,a.dt,a.T,a.out,a.seed,a.amplitude,observer=c.observe)
    except BaseException as e: err=e; raise
    finally:
        c.close(err)
        audit(a.out,a.lead)

if __name__=='__main__': main()
