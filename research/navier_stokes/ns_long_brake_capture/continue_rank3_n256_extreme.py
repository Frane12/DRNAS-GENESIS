"""Pinned, bounded paired N256 continuation from two verified N192 t=.10 checkpoints.
No random initial data, no viscosity change, no rerun. --verify-only hashes and audits source
without writing any files or solving NS.
"""
from pathlib import Path
import argparse,csv,hashlib,subprocess,sys,time,json,zipfile,os,io,math
from fractions import Fraction
import numpy as np
LANES={
'low-primary':dict(artifact=17756239718,zipsha='02cde76011681c32c854bff7144f12fa9e2727876b5968c8aa1033cf378e9d11',cksha='b3ebb7973fe258454057e7a995e957193e911425712f0c916136de57be689c2f',source_dt='.00025',dt='.000125'),
'low-half':dict(artifact=17758674033,zipsha='2092bd0bc5eceb7451f451804c03c9bf7c801eb6e09bcb7e6910771f2081aa16',cksha='dbf17a9b53659526fe21c055d7b86efa5a871b2e526f7e2595fb29f31a9274ca',source_dt='.000125',dt='.0000625'),
}
NU='67/116700'
def digest(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def audit_checkpoint(z,row,n,t):
    assert abs(float(z['t'])-t)<1e-12 and int(z['n'])==n
    assert int(z['cut'])==(n-1)//3
    assert abs(float(z['nu'])-float(Fraction(NU)))<1e-15
    assert float(z['E0'])==221.0
    assert abs(float(z['J'])-float(row['J']))<=1e-12
    assert abs(float(z['E_loss'])-float(row['E_loss']))<=1e-10
    u=z['u'];K=int(z['cut']);assert u.shape==(3,n,n,n//2+1) and u.dtype==np.complex128
    assert np.isfinite(u).all()
    k=np.fft.fftfreq(n,1/n).round();kz=np.fft.rfftfreq(n,1/n).round()
    E=Z=A=leak=div2=0.
    W=np.where((kz==0)|(kz==n/2),1.,2.)[None,:]
    # Slab-wise source validation, no huge 3D auxiliary grids.
    for i,x in enumerate(k):
        a=x*x+k[:,None]**2+kz[None,:]**2
        mask=(abs(x)<=K)&(np.abs(k[:,None])<=K)&(kz[None,:]<=K)
        pv=np.sum(np.abs(u[:,i])**2,axis=0)*W
        E+=float(np.sum(pv))/2;Z+=float(np.sum(pv*a));A+=float(np.sum(pv*a*a))
        leak+=float(np.sum(pv,where=~mask))
        div2+=float(np.sum(np.abs(x*u[0,i]+k[:,None]*u[1,i]+kz[None,:]*u[2,i])**2*W))
    assert leak==0.,('nonzero coefficients outside retained support',leak)
    assert div2/max(Z,1e-300)<=1e-20
    for name,value in [('E',E),('Z',Z),('A',A)]:assert abs(value-float(row[name]))<=1e-9*max(1.,abs(value)),(name,value,row[name])
    assert abs(E+float(z['E_loss'])-221)<=1e-5*221
    return dict(n=n,cut=K,t=float(z['t']),nu=float(z['nu']),E0=221.,E=E,Z=Z,A=A,J=float(z['J']),E_loss=float(z['E_loss']),support_leak=leak,div_relative=div2/max(Z,1e-300))
def verify_source(path,lane):
    info=LANES[lane];assert digest(path)==info['zipsha'],'ZIP SHA mismatch'
    with zipfile.ZipFile(path) as z:
        prefix=lane+'/';manifest={}
        for line in z.read(prefix+'SHA256SUMS').decode().splitlines():
            sha,name=line.split(None,1);name=name.strip()
            assert '/' not in name and name not in manifest and name!='SHA256SUMS'
            with z.open(prefix+name) as stream:assert hashlib.file_digest(stream,'sha256').hexdigest()==sha,(name,'member SHA mismatch')
            manifest[name]=sha
        assert set(manifest)==set(['report.json','segment_00.csv','segment_00.log','segment_00_accepted.npz','segment_01.csv','segment_01.log','segment_01_accepted.npz'])
        assert manifest['segment_00_accepted.npz']==info['cksha']==manifest['segment_01_accepted.npz']
        report=json.loads(z.read(prefix+'report.json'))
        assert report['stop']=='GATE' and report['lane']==lane and report['nu']==NU
        assert abs(float(report['dt'])-float(info['source_dt']))<1e-15
        seg=report['segments'];assert len(seg)==2
        assert float(seg[0]['target'])==.10 and seg[0]['status']=='COMPLETED'
        assert seg[0]['first_failed_gate'] is None
        row=seg[-1]['accepted_last']
        assert row['gate_pass']=='True' and float(row['t'])==.10
        assert seg[-1]['checkpoint_sha256']==info['cksha']
        failure=seg[-1]['first_failed_gate'];assert failure['gate_pass']=='False' and float(failure['t'])>.10
        # The exact audited checkpoint is both segments' last accepted state.
        rows=list(csv.DictReader(io.StringIO(z.read(prefix+'segment_00.csv').decode())))
        assert rows[-1]==seg[0]['accepted_last']==row
        ck=z.read(prefix+'segment_01_accepted.npz')
        assert hashlib.sha256(ck).hexdigest()==info['cksha']
        with np.load(io.BytesIO(ck),allow_pickle=False) as p:meta=audit_checkpoint(p,row,192,.10)
    return ck,dict(source_run=51560502340,artifact_id=info['artifact'],archive_sha256=info['zipsha'],manifest=manifest,anchor_sha256=info['cksha'],anchor=meta,source_gate=failure,source_umax=float(row['umax']),old_dt=float(info['source_dt']),new_dt=float(info['dt']),old_dt_at_new_cut_CFL=float(info['source_dt'])*float(row['umax'])*math.sqrt(3)*85,new_dt_anchor_CFL_estimate=float(info['dt'])*float(row['umax'])*math.sqrt(3)*85)
def available_bytes():
    vals=[]
    try:
        for l in Path('/proc/meminfo').read_text().splitlines():
            if l.startswith('MemAvailable:'):vals.append(int(l.split()[1])*1024)
    except OSError:pass
    for mp,cp in [('/sys/fs/cgroup/memory.max','/sys/fs/cgroup/memory.current'),('/sys/fs/cgroup/memory/memory.limit_in_bytes','/sys/fs/cgroup/memory/memory.usage_in_bytes')]:
        try:
            m=Path(mp).read_text().strip();c=Path(cp).read_text().strip()
            if m!='max':vals.append(int(m)-int(c))
        except (OSError,ValueError):pass
    return min(vals) if vals else None
def write_report(out,report):
    p=out/'report.json';tmp=out/'report.tmp'
    tmp.write_text(json.dumps(report,indent=2));os.replace(tmp,p)
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--lane',choices=LANES,required=True)
    p.add_argument('--zip',required=True)
    p.add_argument('--budget-minutes',type=int,default=125)
    p.add_argument('--verify-only',action='store_true')
    a=p.parse_args()
    assert 1<=a.budget_minutes<=130
    ck,source=verify_source(a.zip,a.lane)
    if a.verify_only:
        print(json.dumps(source,indent=2));return
    out=Path('rank3_n256_extreme_artifacts')/a.lane;out.mkdir(parents=True,exist_ok=True)
    report=dict(scope='N256 exact Fourier padding from respective accepted N192 .10 state; no initial rerun; same ν; matched smaller dt for CFL',lane=a.lane,nu=NU,source=source,segments=[],full_diagnostics_cadence=.0025,per_RK_stage=['D-tail','advective/viscous CFL','finite positive Z'],B_out_scope='full padded at each accepted output; not every internal stage',memory_preflight_bytes=12*1024**3)
    checkpoint=out/'source_anchor.npz';checkpoint.write_bytes(ck);del ck
    assert digest(checkpoint)==LANES[a.lane]['cksha']
    mem=available_bytes();report['available_memory_bytes']=mem
    if mem is None or mem<report['memory_preflight_bytes']:
        report['stop']='MEMORY_PREFLIGHT_GATE'
    else:
        deadline=time.monotonic()+60*a.budget_minutes
        for step,target in enumerate([.12,.15]):
            if deadline-time.monotonic()<120:report['stop']='BUDGET';break
            tag=out/('segment_%02d'%step)
            cmd=[sys.executable,str(Path(__file__).resolve().with_name('rank3_lean256_extreme.py')),'256',LANES[a.lane]['dt'],str(target),NU,str(tag),str(checkpoint)]
            try:
                with open(str(tag)+'.log','w') as log:
                    proc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,timeout=max(1,deadline-time.monotonic()))
                status='COMPLETED' if proc.returncode==0 else 'FAILED_'+str(proc.returncode)
            except subprocess.TimeoutExpired:status='BUDGET_TIMEOUT'
            csvpath=Path(str(tag)+'.csv');newck=Path(str(tag)+'_accepted.npz')
            rows=list(csv.DictReader(csvpath.open())) if csvpath.exists() else []
            accepted=[r for r in rows if r.get('gate_pass')=='True'];failed=[r for r in rows if r.get('gate_pass')=='False']
            stagepath=Path(str(tag)+'_stage_gate.json')
            stage_failure=json.loads(stagepath.read_text()) if stagepath.exists() else None
            item=dict(target=target,status=status,first_failed_full_gate=failed[0] if failed else None,first_failed_stage=stage_failure,accepted_last=None)
            # If budget interrupted a checkpoint write, only rows bound to atomic NPZ are promotable.
            if newck.exists():
                try:
                    with np.load(newck,allow_pickle=False) as p:
                        tck=float(p['t']);matching=[r for r in accepted if abs(float(r['t'])-tck)<1e-12]
                        assert matching,'checkpoint has no corresponding gate-pass row'
                        item['checkpoint']=audit_checkpoint(p,matching[-1],256,tck)
                        item['accepted_last']=matching[-1]
                    item['checkpoint_sha256']=digest(newck)
                    item['unbound_accepted_rows_after_checkpoint']=sum(float(r['t'])>tck+1e-12 for r in accepted)
                    valid=[r for r in accepted if float(r['t'])<=tck+1e-12]
                    item['sampled_h_crossings']=[(p['t'],q['t']) for p,q in zip(valid,valid[1:]) if float(p['H'])*float(q['H'])<0]
                except (AssertionError,OSError,ValueError,KeyError) as ex:
                    item['checkpoint_validation_error']=str(ex);item['accepted_last']=None
            report['segments'].append(item);write_report(out,report)
            if stage_failure or failed:
                report['stop']='GATE';break
            if status!='COMPLETED' or not item['accepted_last'] or abs(float(item['accepted_last']['t'])-target)>1e-12:
                report['stop']=status if status!='COMPLETED' else 'UNVERIFIED_INCOMPLETE';break
            checkpoint=newck
        else:report['stop']='TARGETS_COMPLETE'
    write_report(out,report)
    with (out/'SHA256SUMS').open('w') as f:
        for x in sorted(out.iterdir()):
            if x.is_file() and x.name not in ('SHA256SUMS','report.tmp') and not x.name.endswith('_tmp.npz'):f.write(digest(x)+'  '+x.name+'\n')
    print(json.dumps(report))
if __name__=='__main__':main()
