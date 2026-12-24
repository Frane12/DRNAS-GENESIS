"""Read-only bounded source audit of selected extreme N256/N320 actual fields."""
import argparse,csv,json,math,os,shutil,subprocess,sys,time
from pathlib import Path
import numpy as np
from scipy import fft
from archive_signed_sources import sha
SCRIPT=Path(__file__).with_name('archive_signed_sources_large.py')
def atomic(p,d):
    tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(d,indent=2));os.replace(tmp,p)
def available_memory():
    sysinfo={}
    for line in Path('/proc/meminfo').read_text().splitlines():
        p=line.split();sysinfo[p[0].rstrip(':')]=int(p[1])*1024
    avail=sysinfo.get('MemAvailable',sysinfo['MemFree'])
    try:
        cap=Path('/sys/fs/cgroup/memory.max').read_text().strip()
        if cap!='max':
            current=int(Path('/sys/fs/cgroup/memory.current').read_text())
            stats={k:int(v) for k,v in (x.split() for x in Path('/sys/fs/cgroup/memory.stat').read_text().splitlines())}
            # Inactive file pages can be reclaimed; active anonymous allocations cannot.
            cgroup_avail=max(0,int(cap)-current+stats.get('inactive_file',0))
            avail=min(avail,cgroup_avail)
    except (OSError,ValueError,KeyError):pass
    return avail
def preflight(path,work,cut):
    n=fft.next_fast_len(4*cut+2);n+=n%2;assert n>4*cut and 5*cut<2**.5*n
    scalar=n**3*8;free=shutil.disk_usage(work).free;avail=available_memory()
    # Conservative measured resource gate for the disk-streamed implementation.
    # No spectral cropping or precision reduction ever substituted.
    disk_need=65*scalar+6*2**30
    mem_need=12*scalar+2*2**30
    return dict(padded_n=n,scalar_bytes=scalar,memory_available=avail,memory_required_preflight=mem_need,
        disk_available=free,disk_required_preflight=disk_need,pass_resource=(free>=disk_need and avail>=mem_need),
        estimate='conservative scratch and live-array preflight; not a guarantee of resource completion')
def main():
    p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('output');p.add_argument('--workdir',required=True)
    p.add_argument('--max-minutes',type=float,default=170);p.add_argument('--state-minutes',type=float,default=55);a=p.parse_args()
    roots=list(Path(a.input).rglob('lane_plan.json'));assert len(roots)==1
    plan=json.loads(roots[0].read_text());root=roots[0].parent;out=Path(a.output);out.mkdir(parents=True,exist_ok=True)
    atomic(out/'plan.json',plan)
    n=plan['source']['n'];results=[];statuses=[];start=time.monotonic()
    for item in plan['selected']:
        step=item['step'];path=root/f"state_{step:06d}.npz";m=json.loads(path.with_suffix('.json').read_text())
        assert m['checkpoint_sha256']==item['sha256']==sha(path)
        assert abs(m['row']['t']-item['t'])<1e-14 and m['n']==n and m['anchor_sha256']==plan['source']['anchor_sha256']
        status=dict(step=step,t=item['t'],sha256=item['sha256'],selection_reasons=item['reasons'],resource=preflight(path,a.workdir,int(m['cut'])))
        print('PREFLIGHT',json.dumps(status),flush=True)
        remaining=a.max_minutes*60-(time.monotonic()-start)
        if remaining<180:status.update(outcome='BUDGET_BLOCKED_NOT_PHYSICAL')
        elif not status['resource']['pass_resource']:status.update(outcome='RESOURCE_PREFLIGHT_BLOCKED_NOT_PHYSICAL')
        else:
            tmp=out/f"state_{step:06d}.raw.json"
            log=out/f"state_{step:06d}.log"
            try:
                with open(log,'w') as stream:
                    cp=subprocess.run([sys.executable,str(SCRIPT),str(path),'--out',str(tmp),'--workdir',a.workdir,'--strain-centroid'],
                        stdout=stream,stderr=subprocess.STDOUT,timeout=min(a.state_minutes*60,remaining-60))
                if cp.returncode!=0:status.update(outcome='AUDIT_PROCESS_FAILED_NOT_PHYSICAL',exit_code=cp.returncode)
                else:
                    d=json.loads(tmp.read_text());assert sha(path)==d['sha256']==item['sha256']
                    assert abs(d['t']-m['row']['t'])<1e-14
                    row=m['row']
                    for name in ('E','Z','P','D','H'):
                        assert abs(d[name]-row[name])<1e-8*max(1.,abs(row[name])),(name,d[name],row[name])
                    d.update(native_row=row,native_reason=m['reason'],selection_reasons=item['reasons'],native_checkpoint_sha256=item['sha256'],
                        source_artifact_id=plan['source']['artifact_id'],resource_preflight=status['resource'])
                    atomic(out/f"state_{step:06d}.json",d);tmp.unlink()
                    results.append(d);status.update(outcome='AUDITED')
                    keys=('t','H','Pprime_direct','Hprime','F0','F0prime_direct','nonlinear_source','transport_comm','nl_pressure_joint','nl_deformation','nl_rotation',
                        'joint_heat','mixed_visc_pressure','mixed_visc_strain','gram_anisotropic_norm2','gram_normprime_half_deformation','gram_normprime_half_rotation','gram_normprime_half_pressure','gram_normprime_half_viscosity',
                        'gradient_B0_norm2','gradient_half_dot_direct','grad_transport_comm','grad_transport_strain','grad_nl_pressure_joint','grad_nl_pressure_cubic','grad_nl_deformation','grad_nl_rotation',
                        'centroid_kappa_prime_direct','centroid_transport_comm','centroid_transport_strain','centroid_nl_pressure_joint','centroid_nl_pressure_cubic','centroid_nl_deformation','centroid_nl_rotation','centroid_joint_heat','centroid_mixed_visc_pressure','centroid_mixed_visc_strain',
                        'A_G','A_grad_direct','A_grad_pressure','A_grad_deformation','A_grad_rotation','A_grad_heat','A_grad_mixed','A_grad_transport_strain','A_centroid','A_centroid_prime_direct',
                        'Pprime_residual','F0prime_residual','gradient_tangent_residual','gram_rate_residual','A_grad_residual','A_centroid_residual')
                    print('EXTREME_SIGNED',json.dumps({k:d[k] for k in keys}),flush=True)
            except subprocess.TimeoutExpired:status.update(outcome='AUDIT_TIMEOUT_NOT_PHYSICAL')
        statuses.append(status);atomic(out/'statuses.json',statuses);print('STATUS',json.dumps(status),flush=True)
    atomic(out/'summary.json',results)
    if results:
        keys=[k for k,v in results[0].items() if not isinstance(v,(dict,list))]
        with open(out/'summary.csv','w') as f:
            writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
            for d in results:writer.writerow({k:d[k] for k in keys})
    print('COMPLETE',len(results),'of',len(plan['selected']),flush=True)
if __name__=='__main__':main()
