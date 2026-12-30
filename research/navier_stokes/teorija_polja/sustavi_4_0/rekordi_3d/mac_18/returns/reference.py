"""Only the two specified public archives and the pinned time refinement."""
from pathlib import Path
import hashlib, json, sys, zipfile
import numpy as np
import pandas as pd
from scipy.interpolate import CubicHermiteSpline,CubicSpline
from scipy.optimize import brentq

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def changes(t,y,tol=1.e-9):
    t,y=map(np.asarray,(t,y))
    active=np.flatnonzero(abs(y)>tol)
    ans=[]
    for a,b in zip(active,active[1:]):
        if y[a]*y[b]<0:
            ans.append(dict(left=float(t[a]),right=float(t[b]),
                estimate=float(t[a]-y[a]*(t[b]-t[a])/(y[b]-y[a])),
                to=int(np.sign(y[b]))))
    return ans

def record(t,z,y):
    t,z,y=map(np.asarray,(t,z,y))
    arc=CubicHermiteSpline(t,z,y)
    hits=[]
    level=z[0]*2
    while np.max(z)>=level:
        j=int(np.flatnonzero(z>=level)[0])
        hits.append(dict(k=j,right=float(t[j]),hermite=brentq(lambda x:arc(x)-level,t[j-1],t[j])))
        level*=2
    return hits

def archive(root,tag):
    folder=root/'DRNAS_Codex_globalni_mehanizam_po_klasama/audit_drnas_input'
    zfile=None if tag=='96' else zipfile.ZipFile(root/(tag+'.zip'))
    def read(name):
        return pd.read_csv(folder/name if zfile is None else zfile.open(name),low_memory=False)
    h=read('history.csv')
    b=read('lab/band_dynamics.csv')
    f=read('lab/feedback.csv')
    j=read('lab/joint.csv')
    tr=read('lab/transfer.csv')
    assert len(b)==7*len(h)==7*len(f)
    np.testing.assert_array_equal(b.band,np.tile(np.arange(7),len(h)))
    z,y,t=(h[k].to_numpy() for k in ('enstrophy_mean','Y','t'))
    np.testing.assert_allclose(z*2,f.Z,rtol=1.e-6)
    np.testing.assert_allclose(h.P_mac-h.D,y,atol=1e-10)
    np.testing.assert_allclose(h.Pdot_mac-h.Ddot,h.Ydot,atol=1e-10)
    def bands(k):
        return b[k].to_numpy().reshape(-1,7)
    by=bands('Zdot')/2
    F=bands('F')
    def integ(x):
        return float(np.trapezoid(x,t))
    rates=['stretch','iso','aniso','visc_omega','visc_strain','minus_Ddot','R_center','R_mac']
    channels={a:float(h['B_'+a].iloc[-1]) for a in rates}
    for key in ['iso','aniso']:
        assert abs(channels[key]-integ(h['pressure_'+key]/(2*z*z)))<1.e-9
    B=sum(channels.values())
    H=y/(2*z*z)
    J=integ(y*y/z**3)
    phi=h.Phi.to_numpy()
    assert abs(B-integ(h.Ydot/(2*z*z)))<1.e-9
    assert np.max(abs(F.sum(axis=1)))<1.e-7
    assert np.max(abs(by.sum(axis=1)-y))<1.e-5
    hits=record(t,z,y)
    assert len(hits)==2
    for hit,r in zip(hits,read('lab/crossings.csv').itertuples(),strict=True):
        assert hit['k']==r.k_hi
    mix=tr.iloc[-1]
    assert mix.cut==16 and mix.t==4
    Yhi=by[-1,4:].sum()
    DH=mix.P_high_shells-Yhi
    direct=dict(LL=mix.LL_to_H,mixed=mix.mixed_to_H,HH=mix.HH_to_H,D=DH,
                self_net=mix.HH_to_H-DH,all_net=Yhi,split_error=mix.error_high)
    assert direct['self_net']<0<Yhi
    detail=dict(t=t,E=h.energy_mean,Z=z,Y=y,Yp=h.Ydot,H=H,P=h.P_mac,D=h.D,
                Pp=h.Pdot_mac,Dp=h.Ddot,iso=h.pressure_iso,aniso=h.pressure_aniso,
                quality=h.quality_mask,flag=h.resolution_flag)
    for i in range(7):
        detail['F'+str(i)]=F[:,i]
        detail['Y'+str(i)]=by[:,i]
    pd.DataFrame(detail).to_csv('mobile_'+tag+'.csv',index=False)
    result=dict(samples=len(h),hits=hits,ratio=z[-1]/z[0],
       events={name:changes(t,signal) for name,signal in
               [('F1',F[:,1]),('Y1',by[:,1]),('Yp',h.Ydot),('Y',y),('pressure',h.pressure_signed)]},
       at4=dict(Y=y[-1],Yp=h.Ydot.iloc[-1],Pp=h.Pdot_mac.iloc[-1],Dp=h.Ddot.iloc[-1],
                pressure=h.pressure_signed.iloc[-1],Ybands=[*by[-1,:3],by[-1,3:].sum()]),
       H0=H[0],Hend=H[-1],peak_H_time=t[np.argmax(H)],J=J,channels=channels,
       pressure=channels['aniso']+channels['iso'],unscaled_pressure=integ(h.pressure_signed),
       B=B,B_identity_defect=float(H[0]+B-J-H[-1]),
       E_defect=h.energy_mean.iloc[-1]-h.energy_mean.iloc[0]+.008*integ(z),
       Z_defect=z[-1]-z[0]-integ(y),phi_le_1=int(np.sum(phi<=1)),min_phi=float(phi.min()),
       quality_flags=int((h.quality_mask!=0).sum()),high16=direct,
       joint=j[['t_x','t_b','M_lo_exclusive','M_hi_inclusive','A_R','C','J_M','excess','gap','rho']].to_dict('records'))
    if tag=='96':
        # Right-closed action masks, independent unwrapped radial-two shell.
        frames=read('lab/record_fields.csv')
        k=np.rint(np.fft.fftfreq(96)*96)
        rad=sum(j*j for j in np.meshgrid(k,k,k,sparse=True))
        def field(r):
            raw=(folder/'lab'/r.file).read_bytes()
            assert hashlib.sha256(raw).hexdigest()==r.sha256
            u=np.frombuffer(raw,'<f4').reshape(-1,96,96,96)[:3]
            return np.fft.fftn(u.astype(float),axes=(1,2,3),norm='forward')[:,rad==2]
        ua,ux,ub=map(field,frames.itertuples())
        def cost(a,b,t):
            rate=.004*8*(np.sin(np.pi/96)/(2*np.pi/96))**2
            return 2*rate*np.sum(abs(a-np.exp(-rate*t)*b)**2)/(-np.expm1(-2*rate*t))
        _,tx,tb=frames.t
        extra=cost(ua,ux,tx)+cost(ux,ub,tb-tx)-cost(ua,ub,tb)
        result['root2_action']=extra
        result['root2_share']=extra/j.J_M.iloc[0]
    if zfile:
        zfile.close()
        replay=root/'returns'/tag
        data=pd.read_csv(replay/'curve.csv')
        result['replay']=json.loads((replay/'replay.json').read_text())
        result['replay_hits']=record(data.t,data.Z/2,data.Y/2)
        assert [x['k'] for x in hits]==[x['k'] for x in result['replay_hits']]
    return result

def check(root):
    paths={'base.zip':'ac2dc60510f8eca34eb1a2806e9d4040d508f79759e14af1354add263b28d273',
           'half.zip':'2ee753f1512e7bfc9fef5f715b98cc0abad7e8d3246e027875c8c456c68f73a0',
           'mehanizam.zip':'13f24dd63c50bc1ad28cab053490f9a479b7235c9cfd3bfea428776c428bd7da'}
    assert all(digest(root/k)==v for k,v in paths.items())
    out=dict(sha=paths)
    for tag in ['base','half','96']:
        r=archive(root,tag)
        print(tag,r['hits'],r['high16'],r['pressure'],r['B_identity_defect'])
        out[tag]=r
    work=root/'DRNAS_Codex_globalni_mehanizam_po_klasama/audit_drnas_work'
    out['supplied_cpu']={}
    for tag in ['64','96','96_half','128']:
        a=pd.read_csv(work/('replay'+tag+'.csv'))
        if tag=='96':
            test=pd.read_csv(root/'returns/new96.csv')
            np.testing.assert_allclose(test,a,atol=1e-10,rtol=1e-10)
            out['96_rebuilt_max_abs']=float(abs(test-a).max().max())
        y=CubicSpline(a.t,a.Y)
        r=y.derivative().roots(extrapolate=False)
        out['supplied_cpu'][tag]=dict(records=record(a.t,a.Z,a.Y),Ymax_t=float(max(r,key=y)),
            last=[float(a.t.iloc[-1]),float(a.Z.iloc[-1]),float(a.Y.iloc[-1]),float(y(a.t.iloc[-1],1))],
            Yzeros=changes(a.t,a.Y))
    Path('reference.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')

if __name__=='__main__':
    check(Path(sys.argv[1]))
