#!/usr/bin/env python3
"""Frozen read-only denser pressure audit of the accepted first record + guarded continuation pilot.
No changed trajectory, no new physical dissipation, no continuum certification.
Dense replay must match every original SHA. Continuation begins at exact pinned terminal;
retains original record/log/error history. Any gate failure is an abstention.
"""
import argparse,csv,hashlib,io,json,os,pathlib,sys,time,urllib.request,zipfile
import numpy as np
from scipy import fft
from scipy.integrate import simpson
import NEMESIS_first_doubling_refinement as old
Z0=1348.250064; U0=100.010016; NU=1e-8
PINS={'N320-primary':'0607aac186e4c5ca20ace438048ebd4ce31320508b5e7c18b55f995fe3578c06',
'N320-half':'880b7dd0be2a23fc135222a8d24ea85ebbe991f794ea0cc956d83fc7085fa31d',
'N352-spatial':'74260996bd7ef00491fcb5689001322aee621be390e6e3af6a55bb944eadec05'}
ROOTURL='https://github.com/Frane12/DRNAS-GENESIS/releases/download/drnas-accepted-first-doubling-52281715495/refined-first-doubling-'
LANES=list(PINS); BOUNDS=[0.,.015,.03,.045,None]
PILOT=.065; TARGET=4*Z0; SIGNED_GATE=5e-7; H2_GATE=1e-6
def jdump(x,p):p.write_text(json.dumps(x,indent=2,sort_keys=True))
def gateinfo(lane):
    return {'lane':lane,'h0':2.,'Rsharp':'int w P_full - B_mem; not final P_remaining; no R3 continuum certificate',
            'CFL_gate':old.CFL,'tail_gate':old.TAIL,'H2_gate':H2_GATE,'signed_moment_gate':SIGNED_GATE,
            'original_zip_sha256':PINS[lane]}
def getzip(lane):
    raw=urllib.request.urlopen(ROOTURL+lane+'.zip',timeout=120).read()
    assert hashlib.sha256(raw).hexdigest()==PINS[lane]
    z=zipfile.ZipFile(io.BytesIO(raw)); status=json.loads(z.read('status.json')); summ=json.loads(z.read('summary.json'))
    hist=list(csv.DictReader(io.StringIO(z.read('history_native.csv').decode())))
    assert status['status']=='first numerical doubling reached' and summ['all_accepted_sha_verified']
    assert len(hist)==summ['steps']+1==summ['replay_verified_count']
    return z,status,summ,hist
def loadstate(z,g,file,rec):
    a=np.load(io.BytesIO(z.read(file)));u=a['u']; assert old.digest(u)==str(a['sha'])==rec['sha']
    assert abs(float(a['t'])-float(rec['t']))<1e-12 and np.array_equal(a['k'],g.kflat)
    assert float(a['nu'])==NU and int(a['N'])==g.N
    return g.loadflat(u)
def startidx(hist,t):
    if t is None:return len(hist)-1
    idx=[i for i,r in enumerate(hist) if abs(float(r['t'])-t)<1e-12]
    assert len(idx)==1,(t,idx)
    return idx[0]
def samplefile(t):
    return 'terminal.npz' if t is None else 'sample_%08d.npz'%round(t*1e8)
def clock_metrics(hist,jstart=0,jend=None):
    if jend is None:jend=len(hist)-1
    a=hist[jstart:jend+1];tt=np.array([float(x['t']) for x in a]);zz=np.array([float(x['Z']) for x in a]); aa=np.array([float(x['A']) for x in a]); M=float(a[0]['record'])
    E=float(np.trapezoid(zz,x=tt));duration=float(tt[-1]-tt[0]);Amax=float(aa.max())
    return dict(scope='sampled Amax over accepted native time states and trapezoid E, not rigorous continuum supremum/integral',M=M,delta=duration,E=E,A_initial=float(aa[0]),A_terminal=float(aa[-1]),A_signed_change=float(aa[-1]-aa[0]),Amax=Amax,Amax_index=int(np.argmax(aa))+jstart,Amax_time=float(tt[np.argmax(aa)]),b=E*Amax**.75/M**1.25,b0=E*float(aa[0])**.75/M**1.25,occupancy=E/(M*duration),Amax_over_M3=Amax/M**3,Ediff=(float(a[0]['U'])-float(a[-1]['U']))/(2*NU))
def finite_tails(complete_records,beta=.1):
    """Truncated finite prefix only; a nonnegative lower part of unknown future, not infinity."""
    T=Bstar=H=0.;out=[]
    for j in range(len(complete_records)-1,-1,-1):
        a=complete_records[j];m_nominal=Z0*2**j
        T=a['b0']+2**(-beta)*T
        Bstar=max(a['b0'],2**(-beta)*Bstar)
        H=m_nominal*a['E']+H/2
        out.append(dict(j=j,b0=a['b0'],beta=beta,T_truncated=T,Bstar_truncated=Bstar,H_physical_truncated=H,scope='computed complete finite prefix only; unknown future not set to zero'))
    return list(reversed(out))
class Diagnostic:
    def __init__(self,g):
        self.g=g;cut=g.cut;target=4*cut+2
        n=self.n=tuple(2*fft.next_fast_len((target+2*d-1)//(2*d)) for d in (3,4,2))
        assert all(d*nn>4*cut for d,nn in zip((3,4,2),n))
        f=[3*fft.fftfreq(n[0],1/n[0]),4*fft.fftfreq(n[1],1/n[1]),2*fft.rfftfreq(n[2],1/n[2])]
        self.k=np.meshgrid(*f,indexing='ij',sparse=True);self.l=sum(x*x for x in self.k)
        self.li=np.divide(1,self.l,out=np.zeros_like(self.l),where=self.l>0)
        w=np.full((1,1,n[2]//2+1),2.);w[...,0]=w[...,-1]=1.;self.w=w
        idx=g.kflat//np.array([3,4,2]);self.idx=(idx[:,0]%n[0],idx[:,1]%n[1],idx[:,2])
    def inv(self,x): return fft.irfftn(x,s=self.n,axes=(-3,-2,-1),norm='forward',workers=3)
    def fr(self,x): return fft.rfftn(x,axes=(-3,-2,-1),norm='forward',workers=3)
    def calc(self,u,rec,i):
        g=self.g;k=self.k;l=self.l;w=self.w;idx=self.idx
        a=np.zeros((3,*l.shape),complex);a[:,idx[0],idx[1],idx[2]]=g.sparse(u)
        U,Z,A,_,_=g.metrics(u);M=float(rec['record']);t=float(rec['t']);h=2*(M/Z0)**.25;wt=1/(1+np.log(M/Z0))
        v=self.inv(a);s=np.sqrt(np.sum(v*v,axis=0));e=np.maximum(s-h,0);fac=np.divide(e*e,s,out=np.zeros_like(s),where=s>0)
        qh=fac*v;qhat=self.fr(qh);ph=np.zeros(l.shape,complex)
        for ii in range(3):
            for jj in range(ii,3):ph-=(1 if ii==jj else 2)*k[ii]*k[jj]*self.fr(v[ii]*v[jj])
        ph*=self.li
        dg=sum(-1j*k[j]*np.conj(qhat[j]) for j in range(3))*w
        P=float(np.sum((dg*ph).real))
        G=np.zeros_like(s);B=np.zeros_like(s);us=np.zeros_like(s);advq=0.
        for j in range(3):
            du=self.inv(1j*k[j]*a);ds=np.sum(v*du,axis=0);ds=np.divide(ds,s,out=np.zeros_like(ds),where=s>0)
            G+=np.sum(du*du,axis=0);B+=ds*ds;us+=v[j]*ds
            advq-=float(np.mean(v[j]*np.sum(qh*du,axis=0)))
        qdiv=self.fr(np.where(s>h,1-np.divide(h*h,s*s,out=np.zeros_like(s),where=s>0),0)*us)
        Pibp=float(np.sum((np.conj(qdiv)*w*ph).real));D=NU*float(np.mean(fac*(G-B)+2*e*B));Dall=NU*float(np.mean(s*(G+B)));Dfast=NU*float(np.mean(np.where(s>2*h,s*(G+B),0)));S=float(np.mean(e**3)/3);J=float(np.mean(e**2))
        qflat=qhat[:,idx[0],idx[1],idx[2]];nh=g.sparse(g.Nforce(u));uf=g.sparse(u)
        qN=g.inner(qflat,nh);qF=P+advq;nuq=-NU*g.inner(qflat,uf,g.lf)
        zprime=2*(g.inner(nh,uf,g.lf)-NU*A)
        rec_coeff=wt*wt*S+wt*h/4*J
        on_record=abs(M-Z)<=1e-12*max(1.,M)
        return dict(i=i,t=t,sha=rec['sha'],U=U,Z=Z,A=A,M=M,w=wt,h=h,P=P,Pibp=Pibp,IBPdef=Pibp-P,D3h=D,D3all=Dall,D3_gt_2h=Dfast,S_h=S,J_h=J,record_coefficient=rec_coeff,conditional_memory_rate=rec_coeff*max(zprime/Z,0.) if on_record else 0.,on_record=on_record,Zprime=zprime,GalCorr=qN-qF,full_qN_pressure_def=advq,nu_q_D_def=nuq+D,native_fixed_h_S_t=qN+nuq)
def dense(lane,chunk,out):
    out.mkdir(parents=True,exist_ok=True);z,status,summ,hist=getzip(lane);g=old.Grid(status['N'])
    i0=startidx(hist,BOUNDS[chunk]);i1=startidx(hist,BOUNDS[chunk+1]);u=loadstate(z,g,samplefile(BOUNDS[chunk]),hist[i0]);d=Diagnostic(g)
    smoke=bool(os.environ.get('NEMESIS_SMOKE_ONLY'))
    stride=8 if lane=='N320-half' else 4
    rows=[];verified=0;failure=None;start=time.monotonic()
    try:
        for i in range(i0,i1+1):
            if i>i0:u,_,_=g.step(u,float(hist[i]['h']))
            sha=old.digest(g.sparse(u))
            if sha!=hist[i]['sha']:raise RuntimeError('exact SHA mismatch i=%d t=%s expected=%s got=%s'%(i,hist[i]['t'],hist[i]['sha'],sha))
            verified+=1
            if (i-i0)%stride==0 or i==i1:
                rows.append(d.calc(u,hist[i],i))
            if i%100==0:print('DENSE_PROGRESS',lane,chunk,i,hist[i]['t'],verified,len(rows),flush=True)
            if smoke and i>=i0+8:break
            if time.monotonic()-start>57*60:raise RuntimeError('dense diagnostic wall guard')
        if not smoke:
            endpoint=loadstate(z,g,samplefile(BOUNDS[chunk+1]),hist[i1]);assert old.digest(g.sparse(endpoint))==old.digest(g.sparse(u))
    except Exception as e:failure=str(e)
    result={**gateinfo(lane),'complete_record_tails':finite_tails([clock_metrics(hist)]),'stage':'dense exact-hash replay; no trajectory reset/evolution change','chunk':chunk,'i0':i0,'i1':i1,'number_expected':i1-i0+1,'number_verified':verified,'fine_stride':stride,'coarse_stride':2*stride,'rows':rows,'padded_shape':d.n,'source_clock_metrics':clock_metrics(hist),'failure':failure,'coverage':failure is None and verified==i1-i0+1 and not smoke}
    jdump(result,out/'dense.json');print('DENSE_RESULT',json.dumps({k:v for k,v in result.items() if k!='rows'}),flush=True)
def write_hist(out,rows):
    with open(out/'history_native.csv','w') as f:w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def continue_pilot(lane,out):
    out.mkdir(parents=True,exist_ok=True);z,status,summ,hist=getzip(lane);g=old.Grid(status['N'])
    # Preserve immutable original evidence byte-for-byte; the cumulative CSV appends to it.
    (out/'original_history_native.csv').write_bytes(z.read('history_native.csv'));(out/'original_summary.json').write_bytes(z.read('summary.json'))
    orig_end=len(hist)-1;u=loadstate(z,g,'terminal.npz',hist[-1]);t=float(hist[-1]['t']);record=float(hist[-1]['record']);positive=float(hist[-1]['positive_log_variation'])
    maxt=float(status['max_stage_tail']);maxc=float(status['max_stage_CFL']);dt=.00000875 if lane=='N320-half' else .0000175
    start=time.monotonic();failure=None;reached=False;cross=None
    def append(v,t,h):
        nonlocal record,positive
        U,Z,A,tail,_=g.metrics(v);prev=record;record=max(record,Z);positive+=max(0.,np.log(Z/float(hist[-1]['Z'])))
        hist.append(dict(t=t,h=h,U=U,Z=Z,A=A,tail=tail,record=record,record_increment=record-prev,positive_log_variation=positive,sha=old.digest(g.sparse(v))))
    try:
        while t<PILOT-1e-15:
            if time.monotonic()-start>35*60:raise RuntimeError('continuation wall guard before common checkpoint')
            h=min(dt,PILOT-t);v,tl,cf=g.step(u,h);znew=g.metrics(v)[1]
            if znew>=TARGET:
                lo=0.;hi=h;vhi=v
                for _ in range(24):
                    mid=(lo+hi)/2;vm,tlm,cfm=g.step(u,mid);zm=g.metrics(vm)[1];maxt=max(maxt,tlm);maxc=max(maxc,cfm)
                    if zm<TARGET:lo=mid
                    else:hi=mid;vhi=vm
                    if hi-lo<1e-11:break
                cross={'left':t+lo,'right':t+hi,'target':TARGET};h=hi;v=vhi;reached=True
            t+=h;u=v;maxt=max(maxt,tl);maxc=max(maxc,cf);append(u,t,h)
            if (len(hist)-orig_end-1)%100==0:print('PILOT_PROGRESS',lane,t,len(hist)-orig_end-1,hist[-1]['Z'],maxt,maxc,flush=True)
            if reached:break
    except Exception as e:failure=str(e)
    old.save(out,'terminal_pilot.npz',g,u,t);write_hist(out,hist)
    # Source record and cumulative clocks use exact history; sampled only.
    local=clock_metrics(hist,orig_end) if len(hist)>orig_end+1 else {}
    diag=Diagnostic(g);rows=[diag.calc(loadstate(z,g,'terminal.npz',hist[orig_end]),hist[orig_end],orig_end),diag.calc(u,hist[-1],len(hist)-1)]
    result={**gateinfo(lane),'status':'pilot common checkpoint reached' if failure is None and (abs(t-PILOT)<1e-12 or reached) else 'continuation abstain',
        'original_terminal_sha':hist[orig_end]['sha'],'original_count':orig_end+1,'continued_count':len(hist)-orig_end-1,'tail_max_cumulative':maxt,'CFL_max_cumulative':maxc,
        'failure':failure,'t':t,'dtcap':dt,'record_target':TARGET,'second_record_observed':reached,'crossing':cross,'last':hist[-1],'clock_first_record':clock_metrics(hist,0,orig_end),
        'clock_since_first_record_partial_not_accepted':local,'complete_record_tails':finite_tails([clock_metrics(hist,0,orig_end)]),'pressure_endpoints':rows,'gate_note':'must pass common-checkpoint H2 before extending; this is not full second-record signed matcher'}
    jdump(result,out/'pilot.json');print('PILOT_RESULT',json.dumps(result),flush=True)
def integ(a,method):
    t=np.array([x['t'] for x in a]);lm=np.log(np.array([x['M'] for x in a])/Z0)
    q=simpson if method=='simpson' else np.trapezoid
    def v(k):return float(q([x['w']*x[k] for x in a],x=t))
    # Never infer active record between nodes; plateau-safe Stieltjes trapezoid fallback.
    use_stieltjes=method=='simpson' and all(np.diff(lm)>0)
    B=float((simpson if use_stieltjes else np.trapezoid)([x['record_coefficient'] for x in a],x=lm))
    P=v('P');D=v('D3h');Gal=v('GalCorr');adv=v('full_qN_pressure_def');vis=v('nu_q_D_def')
    return dict(P=P,D3h=D,D3all=v('D3all'),D3_gt_2h=v('D3_gt_2h'),B_mem=B,Rsharp=P-B,GalCorr=Gal,adv_def=adv,visc_def=vis,B_rate=float(q([x['conditional_memory_rate'] for x in a],x=t)),strict_logM=all(np.diff(lm)>0),independent_IBP=v('Pibp'))
def match_dense(root,out):
    out.mkdir(parents=True,exist_ok=True);res={};missing=[]
    for lane in LANES:
        chunks=[]
        for ch in range(len(BOUNDS)-1):
            f=root/('dense-'+lane+'-'+str(ch))/'dense.json'
            if not f.exists():missing.append(str(f));continue
            chunks.append(json.load(open(f)))
        if len(chunks)!=len(BOUNDS)-1:continue
        coverage=all(c['coverage'] for c in chunks) and all(chunks[k]['i1']==chunks[k+1]['i0'] and chunks[k]['rows'][-1]['sha']==chunks[k+1]['rows'][0]['sha'] for k in range(len(chunks)-1))
        if not coverage or any(len(c['rows'])<2 for c in chunks):
            res[lane]=dict(coverage=False,gate=False,failures=[c['failure'] for c in chunks],old_clock=chunks[0]['source_clock_metrics'])
            continue
        summaries={}
        for level in ('fine','coarse'):
            for method in ('simpson','trapezoid'):
                ss=[]
                for c in chunks:
                    rows=c['rows'] if level=='fine' else [r for r in c['rows'] if (r['i']-c['i0'])%c['coarse_stride']==0 or r['i']==c['i1']]
                    ss.append(integ(rows,method))
                vals={k:float(sum(r[k] for r in ss)) for k in ss[0] if k!='strict_logM'}
                vals['strict_logM']=all(r['strict_logM'] for r in ss);summaries[level+'_'+method]=vals
        first=chunks[0]['rows'][0];last=chunks[-1]['rows'][-1];delta=last['w']*last['S_h']-first['w']*first['S_h']
        for v in summaries.values():
            v['expected_Rsharp']=delta+v['D3h']-v['GalCorr']
            v['closure_raw']=v['Rsharp']-v['expected_Rsharp']
            v['closure_accounted']=v['closure_raw']+v['adv_def']+v['visc_def']
        f=summaries['fine_simpson'];c=summaries['coarse_simpson'];err=max(abs(f[k]-c[k])/max(1.,abs(f[k])) for k in ['P','B_mem','Rsharp','D3h','GalCorr'])
        cl=abs(f['closure_raw'])/max(1.,abs(f['expected_Rsharp']))
        res[lane]=dict(coverage=coverage,old_clock=chunks[0]['source_clock_metrics'],complete_record_tails=chunks[0]['complete_record_tails'],n_fine=sum(len(c['rows']) for c in chunks)-len(chunks)+1,
            delta_weighted_S=delta,summaries=summaries,nested_error=err,raw_closure_relative=cl,gate=coverage and f['strict_logM'] and err<SIGNED_GATE and cl<SIGNED_GATE)
    compare={}
    if all(l in res and 'summaries' in res[l] for l in LANES):
        for lane in LANES[1:]:
            a=res[LANES[0]]['summaries']['fine_simpson'];b=res[lane]['summaries']['fine_simpson']
            e=max(abs(a[k]-b[k])/max(1.,abs(b[k])) for k in ['P','B_mem','Rsharp','D3h','GalCorr'])
            compare[lane]=dict(relative=e,gate=e<SIGNED_GATE)
    result=dict(scope='Dense independent numerical pressure-memory quadrature on exactly replayed accepted history; no continuum temporal/space interval certificate',missing=missing,lanes=res,pairs=compare,gate=not missing and len(compare)==2 and all(r['gate'] for r in res.values()) and all(r['gate'] for r in compare.values()))
    jdump(result,out/'dense_matched.json');print('DENSE_MATCHED',json.dumps(result),flush=True)
def compare_h2(a,b):
    x=np.load(a);y=np.load(b);S={tuple(k):i for i,k in enumerate(x['k'])};T={tuple(k):i for i,k in enumerate(y['k'])};xs=x['u'];ys=y['u'];d=den=0.
    for k in S.keys()|T.keys():
        l=sum(z*z for z in k);w=2 if k[2]>0 else 1;v=xs[:,S[k]] if k in S else np.zeros(3);u=ys[:,T[k]] if k in T else np.zeros(3)
        d+=w*l*l*float(np.vdot(v-u,v-u).real);den+=w*l*l*float(np.vdot(u,u).real)
    return float(np.sqrt(d/max(den,1e-300)))
def match_pilot(root,out):
    out.mkdir(parents=True,exist_ok=True);res={};missing=[]
    for lane in LANES:
        f=root/('pilot-'+lane)/'pilot.json'
        if not f.exists():missing.append(str(f))
        else:res[lane]=json.load(open(f))
    pairs={}
    if not missing:
        a=res[LANES[0]]
        for lane in LANES[1:]:
            b=res[lane];same=abs(a['t']-b['t'])<1e-12 and a['second_record_observed']==b['second_record_observed']
            H2=compare_h2(root/('pilot-'+LANES[0])/'terminal_pilot.npz',root/('pilot-'+lane)/'terminal_pilot.npz') if same else None
            mom=max(abs(float(a['last'][k])-float(b['last'][k]))/max(1.,abs(float(b['last'][k]))) for k in ['U','Z','A'])
            pairs[lane]=dict(same_time=same,H2=H2,moment_relative=mom,gate=same and H2<H2_GATE and mom<SIGNED_GATE)
    result=dict(scope='Common checkpoint pilot only; no full second-record causal/signed matcher; first record unchanged',missing=missing,lanes=res,pairs=pairs,
     next_segment_allowed=not missing and len(pairs)==2 and all(r['gate'] for r in pairs.values()) and all(r['failure'] is None and r['tail_max_cumulative']<=old.TAIL and r['CFL_max_cumulative']<=old.CFL for r in res.values()) and not any(r['second_record_observed'] for r in res.values()))
    jdump(result,out/'pilot_matched.json');print('PILOT_MATCHED',json.dumps(result),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('mode',choices=['dense','continue-pilot','match-dense','match-pilot']);p.add_argument('--lane',choices=LANES);p.add_argument('--chunk',type=int);p.add_argument('--root',type=pathlib.Path);p.add_argument('--out',type=pathlib.Path,required=True);a=p.parse_args()
    if a.mode=='dense':dense(a.lane,a.chunk,a.out)
    elif a.mode=='continue-pilot':continue_pilot(a.lane,a.out)
    elif a.mode=='match-dense':match_dense(a.root,a.out)
    else:match_pilot(a.root,a.out)
