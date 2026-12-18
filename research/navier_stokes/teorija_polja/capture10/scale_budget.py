"""CAPTURE10: signed cumulative scale budgets, no singularity inference."""
import argparse, csv, json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'capture08'))
from autoflag import load_base

KS=(2,4,6,8,10,12)
class ScaleCapture:
    def __init__(self,out):
        self.out=Path(out); self.out.mkdir(parents=True,exist_ok=True)
        self.rows=[]; self.f=(self.out/'scale_stream.jsonl').open('w',buffering=1)
    def observe(self,row,a,u,w,sw,lap,k,mask,q,dt,nu):
        # Leray projection drops out against solenoidal a. Retain the same mask.
        N=np.fft.fftn(np.cross(u,w,axisa=0,axisb=0,axisc=0),axes=(-3,-2,-1),norm='forward')*mask
        mass=np.sum(abs(a)**2,axis=0); work=np.real(np.sum(np.conj(a)*N,axis=0))
        z=q*mass; edge=mask&(np.max(abs(k),axis=0)>=.8*np.max(abs(k[:,mask])))
        r={key:float(row[key]) for key in ('t','E','Z','P','D','C','A','H','G','Qdot','omega_max','U_transport','U_pressure','geom_D')}
        r.update(tail_Z=float(z[edge].sum()/max(z.sum(),1e-300)),
                 cfl_adv=float(dt*np.max(np.sum(abs(u),axis=0))*u.shape[-1]/(2*np.pi)),
                 cfl_visc=float(dt*nu*np.max(q[mask])),
                 transfer_total=float(work.sum()))
        r['warning']=bool(r['tail_Z']>.05 or r['cfl_adv']>.5 or r['cfl_visc']>2)
        r['bands']={}
        for j,k0 in enumerate(KS):
            m=(q>=k0*k0)&mask
            E=float(mass[m].sum()/2); Z=float(z[m].sum()/2)
            pi=float(work[m].sum()); d=float(nu*z[m].sum())
            pz=float((q*work)[m].sum()); dz=float(nu*(q*z)[m].sum())
            active=E>1e-10*r['E'] and Z>1e-10*r['Z']
            # Signed ratios: negative net nonlinear transfer is not positive feeding.
            # No division of a vanishing tail; raw margins remain available.
            r['bands'][str(k0)]=dict(E=E,Z=Z,Pi=pi,D=d,net=pi-d,
                PiZ=pz,DZ=dz,netZ=pz-dz,R=pi/d if active and d>0 else None,
                RZ=pz/dz if active and dz>0 else None,active=active,
                relative_net=(pi-d)/max(abs(pi)+d,1e-300))
        self.rows.append(r); self.f.write(json.dumps(r,allow_nan=False)+'\n')
    def finish(self,error=None):
        self.f.close()
        if not self.rows: return
        rows=self.rows; ts=np.array([r['t'] for r in rows]); dt=np.diff(ts)
        warn=np.array([r['warning'] for r in rows]); C=np.array([r['C'] for r in rows])
        peak=int(np.argmax([r['omega_max'] for r in rows]))
        turns=[i for i in range(1,len(rows)) if C[i-1]>0>=C[i]]
        per={}; crossings=[]
        for k in KS:
            b=[r['bands'][str(k)] for r in rows]
            E=np.array([x['E'] for x in b]); Z=np.array([x['Z'] for x in b])
            net=np.array([x['net'] for x in b]); nz=np.array([x['netZ'] for x in b])
            act=np.array([x['active'] for x in b]); valid=act&~warn
            loss=np.r_[0.,np.cumsum(dt*(net[1:]+net[:-1])/2)]
            lossz=np.r_[0.,np.cumsum(dt*(nz[1:]+nz[:-1])/2)]
            for i in range(1,len(rows)):
                if act[i-1] and act[i] and net[i-1]>0>=net[i]:
                    t=float(ts[i-1]+(ts[i]-ts[i-1])*net[i-1]/(net[i-1]-net[i]))
                    crossings.append(dict(k=k,t=t,kind='energy_down',clean=bool(valid[i-1] and valid[i])))
                if act[i-1] and act[i] and nz[i-1]>0>=nz[i]:
                    t=float(ts[i-1]+(ts[i]-ts[i-1])*nz[i-1]/(nz[i-1]-nz[i]))
                    crossings.append(dict(k=k,t=t,kind='enstrophy_down',clean=bool(valid[i-1] and valid[i])))
            per[str(k)]=dict(active_samples=int(act.sum()),clean_active_samples=int(valid.sum()),
                clean_energy_decay_samples=int((valid&(net<0)).sum()),
                clean_enstrophy_decay_samples=int((valid&(nz<0)).sum()),
                energy_budget_error_over_E0=float(np.max(abs(E-E[0]-loss))/rows[0]['E']),
                enstrophy_budget_error_over_Z0=float(np.max(abs(Z-Z[0]-lossz))/rows[0]['Z']),
                peak_R_at_omega=b[peak]['R'],peak_RZ_at_omega=b[peak]['RZ'])
        crossings.sort(key=lambda x:x['t'])
        # Compare actual crossings rather than assuming monotone order by scale.
        def at(i):
            return dict(t=rows[i]['t'],warning=rows[i]['warning'],
                R={k:x['R'] for k,x in rows[i]['bands'].items()},
                RZ={k:x['RZ'] for k,x in rows[i]['bands'].items()})
        result=dict(status='RESEARCH_ONLY',error=str(error) if error else None,
            T_observed=float(ts[-1]),samples=len(rows),omega_max=rows[peak]['omega_max'],
            omega_peak_t=float(ts[peak]),omega_final=rows[-1]['omega_max'],
            warning_samples=int(warn.sum()),first_warning_t=float(ts[np.argmax(warn)]) if warn.any() else None,
            max_tail=max(r['tail_Z'] for r in rows),max_transfer_residual=max(abs(r['transfer_total']) for r in rows),
            bands=per,crossings=crossings,global_reversals=[at(i) for i in turns],omega_peak=at(peak),
            note='Signed net energy and enstrophy transfers across fixed physical cutoffs. Clean flags are heuristic, not certified. Finite truncation cannot prove regularity.')
        (self.out/'scale_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False))
        print('CAPTURE10_RESULT '+json.dumps(result,allow_nan=False),flush=True)

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['tg','mixed'],default='tg')
    p.add_argument('--n',type=int,required=True); p.add_argument('--dt',type=float,required=True)
    p.add_argument('--nu',type=float,required=True); p.add_argument('--T',type=float,required=True)
    p.add_argument('--amplitude',type=float,required=True); p.add_argument('--out',type=Path,default=Path('capture10-out'))
    a=p.parse_args(); c=ScaleCapture(a.out); error=None
    try: load_base().run(a.n,a.nu,a.case,a.dt,a.T,a.out,amplitude=a.amplitude,observer=c.observe)
    except BaseException as e: error=e; raise
    finally: c.finish(error)
if __name__=='__main__': main()
