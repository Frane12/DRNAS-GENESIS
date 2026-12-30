"""Retain every signed crossing, open last window, quality flag and grid control."""
import json,sys,hashlib,gzip
from pathlib import Path
import numpy as np
import pandas as pd
from reference import changes,record

plan=json.loads(Path('protocol.json').read_text())
tol=plan['thresholds']['zero_tol']
def summary(root,n,d,name,T,dt,save):
    case=f'n{n}d{d}'
    base=root/case
    a,p,q=[pd.read_csv(base/(name+tag+'.csv'),float_precision="round_trip") for tag in ('','.pressure','.pad')]
    for series,step in [(a,dt/d),(p,save),(q,T/2)]:
        assert np.isfinite(series.values).all()
        np.testing.assert_allclose(series.t,np.arange(len(series))*step,atol=1.e-13)
        assert abs(series.t.iloc[-1]-T)<1.e-11
    nu=35/5631 if name.startswith('nem') else {'tuned':.007945,'near':.007905729}.get(name,.004)
    stride=round(save*d/dt)
    a0=a.iloc[::stride].reset_index(drop=True)
    np.testing.assert_allclose(a0.t,p.t,atol=1.e-13)
    for k in ['P','D','Y','Yp','Pp','Dp','Z','E']:
        np.testing.assert_allclose(a0[k],p[k],atol=1.e-9)
    for col in ['P','D','Y','Yp','E','Z']:
        np.testing.assert_allclose(a[col],sum(a[col+str(i)] for i in range(7)),atol=1.e-9)
    for frame in [p,q]:
        for cut in ('2','4'):
            np.testing.assert_allclose(frame.P,sum(frame[c+cut] for c in ['LL','LH_HL','HH']),atol=1.e-9)
    def trap(f,t=None):return float(np.trapezoid(f,a.t if t is None else t))
    def diff(x):return x.iloc[-1]-x.iloc[0]
    def windows(y):
        b=np.diff(np.r_[False,y,False].astype(int))
        return [[a.t[i],a.t[j-1]] for i,j in zip(np.flatnonzero(b==1),np.flatnonzero(b==-1))]
    a['Yhigh']=a.Y-a.Y0-a.Y1
    a['Phigh']=a.P-a.P0-a.P1
    a['Fhigh']=sum(a['F'+str(i)] for i in range(2,7))
    events={k:changes(a.t,a[k],tol) for k in ('F1','Y1','Fhigh','Yhigh','P','Pp','Yp','Y')}
    returns=[]
    for ev in events['Y']:
        if ev['to']<0:continue
        i=np.searchsorted(a.t,ev['right'])
        old=a.Z.iloc[:i].max()
        when=np.flatnonzero((a.Z.values>old+1.e-13)&(np.arange(len(a))>=i))
        returns.append(dict(growth=ev['estimate'],old_peak=old,
                            first_sample_above_old_peak=a.t.iloc[when[0]] if len(when) else None))
    down=[e for e in events['F1'] if e['to']==-1]
    skips=[e for e in events['Yp'] if e['to']==-1 and not any(l['right']<=e['left'] for l in down)]
    overlap=windows((a.Y<-tol)&(a.Yhigh>tol))
    ranges=windows((a.Y<-tol)&(a.Fhigh>tol))
    den=2*p.Z**2
    channels={key:trap(p[key]/den,p.t) for key in ('stretch','iso','aniso','viscP','cutP')}
    channels['minus_Dp']=trap(-p.Dp/den,p.t)
    H=a.Y/(2*a.Z**2)
    B=sum(channels.values())
    J=trap(a.Y**2/a.Z**3)
    g=trap(a.Yp/(2*a.Z**2))
    loc={key:trap(p[key],p.t) for key in ('move','transport','pressure','diffusion','dissipation','core_cut')}
    local_err=diff(p.coreE)-sum(loc.values())
    band_err={str(i):dict(E=diff(a['E'+str(i)])-trap(a['F'+str(i)]-2*nu*a['Z'+str(i)]),
                           Z=diff(a['Z'+str(i)])-trap(a['Y'+str(i)])) for i in range(7)}
    errors=dict(E=diff(a.E)+2*nu*trap(a.Z),Z=diff(a.Z)-trap(a.Y),Y=diff(a.Y)-trap(a.Yp),
                P=diff(a.P)-trap(a.Pp),D=diff(a.D)-trap(a.Dp),bands=band_err,
                B_dense_defect=g-diff(H)-J,channel_time_defect=B-g,local=local_err,
                local_time=diff(p.coreE)-trap(p.local_derivative,p.t),
                mask_quadrature=abs(p.mask_quad_error).max(),mask_quadrature_fine_3=abs(q.mask_quad_error).max(),
                pressure_grid_difference_3=float(np.max(abs(p.iloc[[0,len(p)//2,-1]][['iso','aniso','cutP']].values-q[['iso','aniso','cutP']].values))),
                tangent_abs=abs(p.err_Yp).max(),full_PDE_cut=p.rms_cut.max(),poisson=p.poisson.max(),
                div=a['div'].max(),advective_energy=abs(a.flux).max())
    assert max(errors[k] for k in ('pressure_grid_difference_3','tangent_abs','poisson','div','advective_energy'))<1.e-8
    for tag,data in [('series',a),('pressure',p),('padded',q)]:
        dst=Path("data")/case
        dst.mkdir(parents=True,exist_ok=True)
        with gzip.GzipFile(filename=str(dst/(name+'_'+tag+'.csv.gz')),mode='wb',mtime=0) as fil:
            fil.write(data.to_csv(index=False,float_format='%.14g').encode())
    K=(n-1)//3
    with open(base/(name+'.bin'),'rb') as f:
        sha=hashlib.sha256(f.read((2*K+1)**2*(K+1)*48)).hexdigest()
    a0=a.iloc[0]
    return dict(case=case,name=name,nu=nu,dt=dt/d,T=T,n=n,K=K,sha_velocity=sha,
                zero_initial={c:bool(abs(a0[c])<=tol) for c in events},events=events,
                end={k:a[k].iloc[-1] for k in ['E','Z','Y','Yp','P','D','Pp','Dp','F1','Y1','Yhigh','Zh','Zv']},
                initial={k:a0[k] for k in ['E','Z','Y','Yp','P','D','Pp','Dp','F1','Y1','H','C','Zh','Zv']},
                tail_max=max(a['tail']),tail_warning=bool(max(a['tail'])>plan['thresholds']['tail_warning']),
                max_dt_fraction=max(a.dt_fraction),E_high_while_Z_falls=ranges,Y_high_while_Z_falls=overlap,
                no_prior_donor=skips,returns=returns,records=record(a.t,a.Z,a.Y),ratio=max(a.Z)/a.Z[0],
                initial_F1_min=min(a.F1),signed_channels=channels,J=J,H0=H[0],Hend=H.iloc[-1],
                core_initial=p.coreE[0],core_terminal=p.coreE.iloc[-1],integrated_core=loc,errors=errors)

def main(root):
    result=[]
    for name,T,step,sav in plan['runs']:
        rs=[summary(root,n,d,name,T,step,sav) for n,d in plan['grids']]
        assert rs[0]['sha_velocity']==rs[1]['sha_velocity']
        result.extend(rs)
        print(name,rs[-1]['ratio'],'tail',rs[-1]['tail_max'],'max dt',rs[-1]['max_dt_fraction'],
              [(k,[(round(e['estimate'],6),e['to']) for e in rs[-1]['events'][k]]) for k in ['F1','Y1','Yp','Y']])
    def select(test):
        return [r for r in result if r['name']==test]
    assert all(r['Y_high_while_Z_falls'] for r in select('nemM'))
    assert all(len(r['events']['Y'])==1 and r['end']['Y']>0 for r in select('tuned'))
    assert all([e['to'] for e in r['events']['Y']]==[1,-1] and r['ratio']>1
               and r['initial_F1_min']>.049 and r['no_prior_donor'] for r in select('near'))
    Path('panel.json').write_text(json.dumps(result,indent=2,allow_nan=False,default=lambda v:v.item())+'\n')
    cols=[]
    def fmt(e):return ' '.join(('up' if v['to']>0 else 'down')+'@%.8g'%v['estimate'] for v in e)
    for r in result:
        cols.append({**{k:r[k] for k in ['name','n','K','nu','dt','T','ratio','tail_max','tail_warning','max_dt_fraction','sha_velocity']},
                     **{k:fmt(r['events'][k]) for k in r['events']},'records':' '.join(str(v['hermite']) for v in r['records']),
                     'growth_returns':json.dumps(r['returns'],default=float),'overlap':json.dumps(r['Y_high_while_Z_falls'],default=float),
                     'failed_donor_rule':bool(r['no_prior_donor']),'abs_pde_cut':r['errors']['full_PDE_cut'],
                     'Berr':r['errors']['B_dense_defect'],'core_err':r['errors']['local']})
    pd.DataFrame(cols).to_csv('matrix.csv',index=False)
if __name__=='__main__':main(Path(sys.argv[1]))
