"""Checked source selection and evidence manifest for N256 refinement only."""
import argparse,csv,hashlib,json,math,os
from pathlib import Path
import numpy as np
EXPECTED='c5e15a3e02652813351771ee3e4b97658879764c10cf2cde9d59a45b9ec75bf8'
N=256;K=84;NU=.00265
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def rows(path):
    if not path.exists() or path.stat().st_size==0:return []
    with path.open() as f:return list(csv.DictReader(f))
def checkpoint(path,n,K):
    with np.load(path,allow_pickle=False) as ck:d={k:ck[k] for k in ck.files}
    assert int(d['n'])==n and int(d['m'])==1 and float(d['nu'])==NU
    h=d['h'];assert h.shape==(3,n,n,n//2+1) and np.isfinite(h).all()
    k=np.fft.fftfreq(n)*n;z=np.fft.rfftfreq(n)*n
    k2=k[:,None,None]**2+k[None,:,None]**2+z[None,None,:]**2
    mask=(abs(k[:,None,None])<=K)&(abs(k[None,:,None])<=K)&(abs(z[None,None,:])<=K)
    assert np.linalg.norm(h[:,~mask])<=2e-13*np.linalg.norm(h)
    div=k[:,None,None]*h[0]+k[None,:,None]*h[1]+z[None,None,:]*h[2]
    assert np.linalg.norm(div)<=2e-11*np.linalg.norm(h)
    en=np.sum(abs(h)**2,axis=0)*np.where((z==0)|(z==n/2),1,2);v=k2*en;p=k2*v;hi=k2>(.8*K)**2
    info=dict(t=float(d['t']),M=float(d['M']),E=.5*float(en.sum())/n**6,Z=.5*float(v.sum())/n**6,D=NU*float(p.sum())/n**6,
              tail_Z=float(v[hi].sum()/v.sum()),tail_D=float(p[hi].sum()/p.sum()),n=n,K=K)
    assert info['Z']>0 and info['D']>0 and info['M']>=info['Z']*(1-2e-13)
    for name in ('step','factor','max_dt'):
        if name in d:info[name]=d[name].item()
    assert info['tail_D']<=.05 and info['tail_Z']<=.01
    return d,info
def prepare(source,dest,segment,target):
    run=json.loads((source/'lane/run.json').read_text())
    assert run['dt_factor']==.5 and run['max_dt']==.004 and run['stop_on_tail'] and run['termination']=='horizon'
    assert int((source/'solver.exit').read_text())==0
    if segment==1:
        p=source/'lane/latest-anchor.npz';assert sha(p)==EXPECTED
        old,info=checkpoint(p,192,63)
        assert info['t']==2.8 and run['last']['step']==6602 and run['last']['eligible']
        h=old['h'];q=np.zeros((3,N,N,N//2+1),complex)
        for x,X in [(slice(0,64),slice(0,64)),(slice(192-63,192),slice(N-63,N))]:
            for y,Y in [(slice(0,64),slice(0,64)),(slice(192-63,192),slice(N-63,N))]:
                q[:,X,Y,:64]=h[:,x,y,:64]*(N/192)**3
        d=dict(h=q,n=N,K=K,m=1,nu=NU,t=info['t'],M=info['M'],step=6602,factor=.5,max_dt=.004)
        del old,h,q
    else:
        p=source/'lane/latest-eligible-anchor.npz'
        previous=json.loads((source/'segment-summary.json').read_text())
        assert previous['continue_segment'] and previous['solver_exit']==0
        assert sha(p)==previous['next_checkpoint']['sha256']
        d,info=checkpoint(p,N,K)
        assert int(d['K'])==K and info['step']==run['nsteps'] and info['t']==run['configured_T']
    assert info['t']<target and target<=3.2
    sourcehash=sha(p)
    np.savez(dest,**d)
    del d
    _,embedded=checkpoint(dest,N,K)
    errors={k:abs(embedded[k]-info[k])/max(abs(info[k]),1e-300) for k in ('E','Z','D')}
    assert max(errors.values())<2e-13,errors
    result=dict(source_sha256=sourcehash,source_file=p.name,source_n=info['n'],source_K=info['K'],t=info['t'],step=embedded['step'],M=info['M'],
                source=info,embedded=embedded,invariant_relative_errors=errors,
                embedded_E=embedded['E'],embedded_Z=embedded['Z'],embedded_D=embedded['D'],
                target=target,segment=segment,**{k:run[k] for k in ('E0','Z0','P0','D0')})
    print(json.dumps(result,indent=2))
def audit(root,target,segment):
    result=dict(segment=segment,target=target,continue_segment=False,next_checkpoint=None)
    def finish():
        (root/'segment-summary.json').write_text(json.dumps(result,indent=2)+'\n')
        print(json.dumps(result,indent=2))
        with open(os.environ['GITHUB_OUTPUT'],'a') as f:f.write('continue='+str(result['continue_segment']).lower()+'\n')
    if not (root/'lane/run.json').exists():
        result['termination']='no_integration_evidence';finish();return
    run=json.loads((root/'lane/run.json').read_text())
    parent=json.loads((root/'parent.json').read_text())
    rc=int((root/'solver.exit').read_text()) if (root/'solver.exit').exists() else -1
    result.update(solver_exit=rc,termination=run['termination'],parent=parent,peak_rss_mib=run.get('peak_rss_mib'),rejected=run.get('rejected'))
    g=rows(root/'lane/global.csv');s=rows(root/'lane/signed.csv');b=rows(root/'lane/sector.csv')
    steps=rows(root/'lane/steps.csv')
    for j,st in enumerate(steps):
        if st['eligible'] is None:
            assert rc!=0 and j==len(steps)-1;continue # incomplete final line only on killed process
        dt=float(st['dt']);assert dt>0 and dt<=.5*min(.004,float(st['advective_limit']),float(st['diffusive_limit']))+1e-12
        if st['eligible']=='True':assert float(st['tail_D'])<=.05 and float(st['tail_Z'])<=.01
        else:
            assert j==len(steps)-1 and run['termination'] in ('tail_gate','numerical_or_degenerate_gate')
    if g and s and b:
        m=min(len(g),len(s),len(b))
        if rc==0:assert len(g)==len(s)==len(b)
        g,s,b=g[:m],s[:m],b[:m]
        assert abs(float(g[0]['t'])-parent['t'])<1e-12 and int(g[0]['step'])==parent['step']
        clocks=dict(Jplus=0.,Baction=0.,complement=0.,G2Z=0.);prev=None;out=[]
        for r,v,y in zip(g,s,b):
            t,z,P,D,H=map(float,(r['t'],r['Z'],r['P'],r['D'],r['H']))
            assert float(r['tail_D'])<=.05 and float(r['tail_Z'])<=.01 and r['eligible']=='True'
            assert t==float(v['t'])==float(y['t'])
            HB=float(y['H_B']);HC=float(y['H_B_minus_d0'])
            assert abs(float(y['H_A'])+HC-H)<1e-8*max(1.,abs(H))
            assert abs(HB-float(y['d0'])-HC)<1e-10
            assert abs(float(v['D_omega_mag'])+float(v['D_omega_dir'])-D)<1e-9
            G=max(P,0)**4/(z*z*D**3)
            rates=dict(Jplus=max(H,0)**2/z**3,Baction=max(HB,0)**2/z**3,complement=max(HC,0)**2/z**3,G2Z=G*G*z)
            if prev:
                for k in clocks:clocks[k]+=(t-prev[0])*(rates[k]+prev[1][k])/2
            out.append(dict(t=t,Z=z,P=P,D=D,H=H,R=P/D,G=G,H_B=HB,H_B_minus_d0=HC,**{k+'_rate':v for k,v in rates.items()},**{k+'_segment_sampled':v for k,v in clocks.items()}));prev=t,rates
        with (root/'G-Jplus-sector.csv').open('w') as f:
            w=csv.DictWriter(f,fieldnames=out[0].keys());w.writeheader();w.writerows(out)
        result['last_eligible_sample']=out[-1]
    result['preserved_checkpoints']={}
    for name in ('latest-eligible-step.npz','latest-eligible-anchor.npz'):
        p=root/'lane'/name
        if p.exists():
            _,i=checkpoint(p,N,K)
            result['preserved_checkpoints'][name]=dict(**i,sha256=sha(p))
    if rc==0 and run['termination']=='horizon' and 'last_eligible_sample' in result:
        i=result['preserved_checkpoints']['latest-eligible-anchor.npz']
        assert i['t']==target and result['last_eligible_sample']['t']==target
        result['next_checkpoint']=i
        result['continue_segment']=bool(segment<3 and target<3.2)
    finish()
if __name__=='__main__':
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='op',required=True)
    q=sub.add_parser('prepare');q.add_argument('source',type=Path);q.add_argument('dest',type=Path);q.add_argument('--segment',type=int,required=True);q.add_argument('--target',type=float,required=True)
    q=sub.add_parser('audit');q.add_argument('root',type=Path);q.add_argument('--segment',type=int,required=True);q.add_argument('--target',type=float,required=True)
    a=p.parse_args()
    if a.op=='prepare':prepare(a.source,a.dest,a.segment,a.target)
    else:audit(a.root,a.target,a.segment)
