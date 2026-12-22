"""TRANSIENT20 spatial follow-up with symbolic-free reuse of CAPTURE and archived TG64."""
import argparse,hashlib,json,sys
from pathlib import Path
import numpy as np
from paired import digest_zip,summarize,compare,S18
class InitialOnly(Exception):pass
def initial(eng):
    sys.path.insert(0,str(eng));import autoflag
    engine=autoflag.load_base();ref=None;checks={}
    for n in (64,96):
        def observe(row,a,*_):
            nonlocal ref
            assert row['t']==0
            k=np.rint(np.fft.fftfreq(n)*n);mask=np.logical_and.reduce(np.broadcast_arrays(abs(k[:,None,None])<=1,abs(k[None,:,None])<=1,abs(k[None,None,:])<=1))
            idx=np.r_[n-1,np.arange(2)]
            core=np.ascontiguousarray(a[:,idx][:,:,idx][:,:,:,idx])
            if ref is None:ref=core.copy()
            err=float(np.max(abs(core-ref)));off=float(np.max(abs(a[:,~mask])))
            assert max(err,off)<1e-12
            checks[str(n)]=dict(coefficient_max_abs_error=err,off_support_max_abs=off,E0=row['E'],Z0=row['Z'])
            raise InitialOnly
        try:engine.run(n,.01,'tg',.0025,.0025,None,amplitude=2,observer=observe)
        except InitialOnly:pass
        else:raise RuntimeError('No initial observer')
    return dict(reference_n=64,reference_SHA256=hashlib.sha256(ref.tobytes()).hexdigest(),checks=checks)

def main():
    p=argparse.ArgumentParser();p.add_argument('--engine',type=Path);p.add_argument('--dns',type=Path);p.add_argument('--base',type=Path);p.add_argument('--out',type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    if a.engine:
        d=initial(a.engine);(a.out/'initial_spectrum.json').write_text(json.dumps(d,indent=2));print(json.dumps(d),flush=True)
    if a.dns:
        spec=json.loads((a.dns/'spec.json').read_text())
        assert spec==dict(case='tg',n=96,steps=1200,T=3,nu='1/100',amplitude=2)
        raw=[];lines=(a.dns/'stream.jsonl').read_text().splitlines();partial=False
        for i,line in enumerate(lines):
            try:raw.append(json.loads(line))
            except json.JSONDecodeError:
                if i!=len(lines)-1:raise
                partial=True
        base,_,m=digest_zip(a.base.read_bytes(),'base')
        rows=[]
        for r in raw:
            rows.append(dict(S18.budget(r,.01),tau=r['tau'],E=r['E'],omega_max=r['omega_max'],tail_scale=r['tail_enstrophy'],
                Bprime=r['Pdot'],Dprime=r['Ddot'],Hnative=r['H'],prod=r['P'],diss=r['D'],
                **{'raw_'+k:r[k] for k in ('Ddot_stretch','Ddot_transport','Ddot_visc')},
                **{'raw_'+k:2*r['Z']**3*r[k] for k in ('U_stretch','U_deform','U_transport','U_pressure','U_visc')}))
        base=base[:len(rows)]
        out=dict(base=summarize(base)[0],fine=summarize(rows)[0],matched_max_absolute=compare(base,rows),
                 partial_final_json=partial,planned_T=3.,complete=abs(rows[-1]['t']-3)<1e-12,
                 max_cfl_adv=max(r['cfl_adv'] for r in raw),max_cfl_visc=max(r['cfl_visc'] for r in raw),base_source=m)
        (a.out/'spatial-summary.json').write_text(json.dumps(out,indent=2,allow_nan=False))
        print('TG96 spatial report, no continuum certification',json.dumps(out,allow_nan=False),flush=True)
if __name__=='__main__':main()
