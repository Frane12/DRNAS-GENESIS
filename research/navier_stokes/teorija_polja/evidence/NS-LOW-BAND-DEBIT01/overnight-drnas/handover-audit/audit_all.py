import csv,json,hashlib,io
import numpy as np
from zipfile import ZipFile
from pathlib import Path
base=Path(__file__).parent
records={}
hashes=['d96fdab5723d5edf53b21847c70cc108fb6ce39198857492cb32441085dbd241','7578a8bc65f3795d8bd5bf924980cb9c791da17a00d44d312a1eb042652e6854','7091abad16148559c509d5c4faa9a4ead4201d258434333432783eb5b2d4870f']
for name,digest in zip(('base','dt2','n96'),hashes):
 p=base/(name+'.zip'); assert hashlib.sha256(p.read_bytes()).hexdigest()==digest
 z=ZipFile(p); assert z.testzip() is None
 j=lambda n:json.loads(z.read(n))
 s=j('capture/handover_status.json'); f=j('final.json'); n=f['records'][0]
 a=[json.loads(l) for l in z.read('capture/handover.jsonl').splitlines()]
 v=lambda k:np.array([r[k] for r in a])
 rec=list(csv.DictReader(io.StringIO(z.read('capture/history.csv').decode())))
 w=lambda k:np.array([float(r[k]) for r in rec])
 tt=w('t'); Y=w('P')-w('D'); Z=w('Z')
 t=v('t'); assert len(t)==151 and s['complete']
 I=lambda x:np.trapezoid(x,t)
 tx=np.r_[t[t<n['t']],n['t']]
 Ir=lambda x:np.trapezoid(np.interp(tx,t,x),tx)
 roots=[float(tt[i]-(tt[i+1]-tt[i])*Y[i]/(Y[i+1]-Y[i])) for i in range(len(tt)-1) if Y[i]*Y[i+1]<0]
 K=v('K'); M=v('M'); W3=v('W3'); kl=K/(3*W3)
 ww=v('W3prime_projected'); full=v('W3prime_full'); delta=full-ww
 at=Y.clip(min=0)**2/Z**3
 extra=K[-1]-K[0]-I(kl*ww)+(4/3)*np.sum((K[:-1]+K[1:])/2*np.diff(np.log(M)))
 sdrive=v('N2')*15; sloss=v('m2')/60
 source=lambda x:kl*(x+v('W4'))
 out=dict(final=f,status=s,initial=j('capture/initial_alignment.json'),
    waves=roots,wave_peak_H=[max(Y[(tt>l)&(tt<=r)]) for l,r in zip(roots[::2],(roots+[tt[-1]])[1::2])],
    wave_Jplus=[np.trapezoid(np.interp(np.r_[l,tt[(tt>l)&(tt<r)],r],tt,at),np.r_[l,tt[(tt>l)&(tt<r)],r]) for l,r in zip(roots[::2],(roots+[tt[-1]])[1::2])],Jplus_dense=np.trapezoid(at,tt), W_end={k:v(k)[-1] for k in ('W2','W2minus','W3','W4','K','M','H','F')},
    K_max=np.max(K),K_min=np.min(K),transfer_min=np.min(v('handover_slack')), R_at_record_full=Ir(source(full)),
    R_at_record_projected=Ir(source(ww)),R_final_full=I(source(full)),R_final_projected=I(source(ww)),
    split_K_integrals=dict(quartic=I(kl*-v('W4')),turn=I(kl*3*v('turn_3')),pressure=I(kl*-3*v('pressure_3')),
                          gradient=I(kl*v('visc_K_gradient')),curvature=I(kl*v('visc_K_curvature')),cross=I(kl*v('visc_K_cross')),
                          projection=I(kl*-delta),global_pressure0=I(-v('pressure_0'))),
    G_comp=I(sloss)/I(sdrive),Sg_integral=I(v('Sg')),Sg_drive=I(sdrive),Sg_mismatch=I(sloss),
    Sg_square_error=np.max(abs(sdrive-sloss-v('Sg'))),Sg_logquad=I(v('Sg')/v('Z')),
    W3_full_positive=int(sum(full>0)), W3_projected_negative=int(sum(ww<0)),W3_projected_negative_active=int(sum((ww<0)&(v('H')>0))),
    W3_end_derivatives=[full[-1],ww[-1]],W3_maxgap=np.max(abs(delta)),W3_max_reconstruction=np.max(abs(v('W3prime_full_reconstruction_defect'))),
    W3_projected_quad_defect=W3[-1]-W3[0]-I(ww),K_time_quad_defect=extra,
    Pprime_maxgap=np.max(abs(v('Pprime_full')-v('Pprime_projected'))))
 records[name]=out
 if name=='base':
    fields={k:v(k) for k in ('t','W2','W2minus','W3','W4','K','H','P','D','Sg','W3prime_full','W3prime_projected','tail_enstrophy','pressure_3','turn_3','visc_K_hessian')}
    ini=z.read('capture/state-0000.npz')
 elif name=='dt2':
    ini2=z.read('capture/state-0000.npz')
    dat=np.load(io.BytesIO(ini));dat2=np.load(io.BytesIO(ini2))
    records['initial_file_identical']=ini==ini2
    records['initial_arrays_identical']={k:bool(np.array_equal(dat[k],dat2[k])) for k in dat.files}
    assert np.max(abs(fields['t']-t))<1e-12
    records['common_time_maxabs']={k:np.max(abs(v(k)-x)) for k,x in fields.items()}
 else:
    dat=np.load(io.BytesIO(ini)); fine=np.load(io.BytesIO(z.read('capture/state-0000.npz')))
    axis=np.r_[np.arange(32),np.arange(64,96)]
    coarse=fine['v'][:,axis,:,:][:,:,axis,:][:,:,:,:33]
    records['initial_common_max_abs']=float(np.max(abs(coarse-dat['v'])))
    assert np.max(abs(fields['t']-t))<1e-12
    records['grid_common_time_maxabs']={k:np.max(abs(v(k)-x)) for k,x in fields.items()}
    for k in ('final','initial','status'): pass
with ZipFile(base/'summary.zip') as archive:
    assert hashlib.sha256((base/'summary.zip').read_bytes()).hexdigest()=='122a35d74f55f7a785030bc12b66ae56486e65c866cc55f003e602f23a419ac1'
    assert archive.testzip() is None
    d=json.loads(archive.read('matched.json'))
    for tag,k in [('mix64','base'),('mix64dt2','dt2'),('mix96','n96')]:
        assert d[tag]['status']==records[k]['status']
        assert d[tag]['initial']==records[k]['initial']
        assert d[tag]['tail']==records[k]['final']['max_tail']
        assert d[tag]['minimum_handover_slack']==records[k]['transfer_min']
        assert d[tag]['max_quadrature_defect']==records[k]['W3_max_reconstruction']
    records['matched_summary_verified']=d
print(json.dumps(records,indent=2,default=lambda v:v.item()))
