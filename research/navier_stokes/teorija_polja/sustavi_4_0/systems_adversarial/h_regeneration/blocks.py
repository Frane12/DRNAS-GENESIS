"""One running maximum. All integrals use the same time history, including the open end."""
import json,sys
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicHermiteSpline,CubicSpline
from scipy.optimize import brentq
import pandas as pd

LOG2=np.log(2.)
def cost(x,h):
    return np.log(np.maximum(x,h)/h)

def cuts(fun,x,eps=0.):
    y=fun(x)-eps
    vals=list(x[y==0])
    for i in np.flatnonzero(y[:-1]*y[1:]<0):
        vals.append(brentq(lambda z:fun(z)-eps,x[i],x[i+1]))
    return np.unique(vals)

def quad(grid,n=12):
    nodes,weights=np.polynomial.legendre.leggauss(n)
    d=np.diff(grid)[:,None]/2
    return (grid[:-1,None]+d*(nodes+1)).ravel(),(d*weights).ravel()

def history(path,stride=1,scale=1.,h=.05):
    df=pd.read_csv(path,float_precision='round_trip')
    # Keep both overflow attempts verbatim on disk. A fixed stop before the
    # tail burst prevents false extra doublings from FP64/RK instability.
    if path.stem in ('deepB','deepBshift'):
        df=df.loc[df.t<=14.]
    df=df.iloc[np.unique(np.r_[np.arange(0,len(df),stride),len(df)-1])]
    t=df.t.to_numpy()/scale
    a,end=t[0],t[-1]
    nu=(.0001 if path.stem.startswith("quick") else .00014 if path.stem.startswith("deep") else .0016 if path.stem.startswith('pulse') else .004 if path.stem.startswith('ref_') else
        .000002 if path.stem.startswith(('long','inv')) else
        float(json.loads(Path('nu.json').read_text())[path.stem.split('_')[0]]))*scale
    val=lambda name,degree:df[name].to_numpy()*scale**degree
    e,z,y,yp,d,dp=[val(k,i) for k,i in zip(['E','Z','Y','Yp','D','Dp'],[2,2,3,4,3,4])]
    assert np.isfinite(df.to_numpy()).all() and (z>0).all() and np.all(np.diff(t)>0)
    E=CubicHermiteSpline(t,e,-2*nu*z)
    Z=CubicHermiteSpline(t,z,y)
    Y=CubicHermiteSpline(t,y,yp)
    D=CubicHermiteSpline(t,d,dp)
    F=CubicSpline(t,np.stack([val(f'F{i}',3) for i in range(5)]),axis=1)
    H=lambda t:Y(t)/(2*Z(t)**2)
    F2=lambda t:Z(t)*Y(t,1)-2*Y(t)**2
    # Split Z into monotone arcs and rejoin the prior record only on rising arcs.
    points=np.unique(np.r_[t,Z.derivative().roots(extrapolate=False)])
    points=points[(points>=a)&(points<=end)]
    peaks=np.maximum.accumulate(Z(points))
    def R(v):
        return np.maximum(Z(v),peaks[np.searchsorted(points,v,side='right')-1])
    rho=lambda v:np.log(R(v)/z[0])
    A=lambda v:(Y(v)+2*D(v))/(2*np.sqrt(Z(v))*R(v)**1.5)
    extra=[]
    for l,r,old in zip(points[:-1],points[1:],peaks[:-1]):
        if Z(l)<old<Z(r):
            extra.append(brentq(lambda x:Z(x)-old,l,r))
    hits=[a]
    while z[0]*2**len(hits)<=peaks[-1]:
        k=z[0]*2**len(hits)
        i=np.searchsorted(peaks,k)
        hits.append(brentq(lambda x:Z(x)-k,points[i-1],points[i]))
    # Subscan threshold contacts. No claim to isolate hidden physical roots.
    probe=np.unique(np.r_[np.linspace(t[:-1],t[1:],9).ravel(),points,extra,hits])
    hturn=cuts(F2,probe)
    grid=np.unique(np.r_[points,extra,hits,hturn,cuts(Y,probe),cuts(A,probe,h),cuts(H,probe,h)])
    # Resolve the logarithmic derivative just above a small clipping threshold.
    refined=[]
    for cut in np.r_[cuts(A,probe,h),cuts(H,probe,h),a]:
        j=np.searchsorted(grid,cut)
        for neighbor in (j-1,j+1):
            if 0<=neighbor<len(grid):
                refined.extend(cut+(grid[neighbor]-cut)*np.exp2(-np.arange(1.,15.)))
    grid=np.unique(np.r_[grid,refined])
    v,dt=quad(grid)
    zz,yy,dd=Z(v),Y(v),D(v)
    ydot=Y(v,1)
    HH,AA=H(v),A(v)
    rr=rho(v)
    front=(zz==R(v))&(yy>0)
    drho=np.where(front,yy/zz,0.)
    hmask,amask=HH>h,AA>h
    dh=np.divide(zz*ydot-2*yy**2,zz*yy,out=np.zeros_like(v),where=hmask)
    # R_exact/mu = (log(mu))' + alpha, using the full projected j and D'.
    da=np.divide(ydot+2*D(v,1),yy+2*dd,out=np.zeros_like(v),where=amask)-np.where(amask,.5*yy/zz,0.)
    bandroots=[]
    rawroots=[]
    for i in range(5):
        times=cuts(lambda v:F(v)[i],probe)
        rawroots.append([dict(t=x,slope=F(x,1)[i]) for x in times])
        times=times[(times>a)&(times<end)]
        bandroots.append([dict(t=x,sign_after=int(np.sign(F(x,1)[i]))) for x in times
                          if abs(F(x,1)[i])>1e-10*scale**4])
    blocks=[]
    J=1
    while J<len(hits) or J==1:
        b=J*LOG2
        complete=len(hits)>2*J
        stop=hits[2*J] if complete else end
        l=hits[J] if len(hits)>J else None
        w=np.clip(2-rr/b,0,1)
        wend=0. if complete else np.clip(2-rho(stop)/b,0,1)
        prefix=(v<stop)
        interval=prefix&(rr>=b)
        dr=drho*interval/b
        total=lambda x: float(dt@x)
        weighted=lambda x:total(w*prefix*x)
        L=total(dr*cost(HH,h))
        delta=total(dr*(cost(AA,h)-cost(HH,h)))
        ibp1=cost(H(a),h)+weighted(dh)-wend*cost(H(stop),h)
        slow=weighted(drho*~amask)
        r_end=min(2*b,float(rho(stop)))
        area=r_end if r_end<=b else b+(r_end-b)-(r_end-b)**2/(2*b)
        ibp3=cost(A(a),h)+weighted(da)-1.5*area+1.5*slow-delta-wend*cost(A(stop),h)
        price=nu*b/h*np.exp(-L) if complete else None
        row=dict(J=J,complete=complete,start=l,end=stop,mass=total(dr),L=L,
                 delta=delta,I1=ibp1,I3=ibp3,err1=ibp1-L,err3=ibp3-L,
                 initH=cost(H(a),h),initA=cost(A(a),h),edgeH=wend*cost(H(stop),h),edgeA=wend*cost(A(stop),h),
                 area=area,area_error=weighted(drho)-area,slow=slow,work=weighted(da),
                 on=weighted(dh*front),off=weighted(dh*~front),
                 off_in=weighted(dh*~front*interval),on_in=weighted(dh*front*interval),
                 early=weighted(dh*~interval),Z_local_error=None if l is None else Z(stop)-Z(l)-Y.integrate(l,stop),
                 E_local_error=None if l is None else E(stop)-E(l)+2*nu*Z.integrate(l,stop),
                 pos_on=weighted(np.maximum(dh,0)*front),neg_on=weighted(np.minimum(dh,0)*front),
                 pos_off=weighted(np.maximum(dh,0)*~front),neg_off=weighted(np.minimum(dh,0)*~front),
                 clip_loss=total(2*nu*zz*interval*front)-nu*b/h*total(dr*np.exp(-cost(HH,h))) if complete else None,
                 jensen_gap=nu*b/h*total(dr*np.exp(-cost(HH,h)))-price if complete else None,
                 price=price,energy=None if l is None else E(l)-E(stop),
                 energy_front=total(2*nu*zz*interval*front),
                 energy_else=total(2*nu*zz*interval*~front),
                 tail_max=float(df.loc[df.t<=stop*scale+1e-10,'tail'].max()),
                 raw_H_up=total(np.maximum(0,(zz*ydot-2*yy**2)/(2*zz**3))*interval),
                 raw_H_down=total(np.minimum(0,(zz*ydot-2*yy**2)/(2*zz**3))*interval),
                 off_front_time=total(interval*~front),
                 F_net=[total(interval*g) for g in F(v)],
                 F_up=[total(interval*np.maximum(0,g)) for g in F(v)],
                 F_loss=[total(interval*np.minimum(0,g)) for g in F(v)])
        blocks.append(row)
        if not complete:break
        J*=2
    back=[]
    for k,item in enumerate(bandroots[0]):
        if item['sign_after']!=1:continue
        lo=item['t']; hi=bandroots[0][k+1]['t'] if k+1<len(bandroots[0]) else end
        net=F.integrate(lo,hi)
        back.append(dict(start=lo,end=hi,open=hi==end,lo=H(lo),hi=H(hi),
                         Z_ratios=[Z(lo)/z[0],Z(hi)/z[0]],F=[net[0],net[1],sum(net[2:])]))
    return dict(name=path.stem,scale=scale,h0=h,nu=nu,end=end,n=len(t),hits=hits,blocks=blocks,
                peak=peaks[-1]/z[0],Hturns=hturn.tolist(),H_early=hturn[0] if len(hturn) else None,
                returns=back,front_rejoins=extra,H_cross=cuts(H,probe,h).tolist(),A_cross=cuts(A,probe,h).tolist(),raw_band_contacts=rawroots,all_bands=bandroots,Y_zeros=cuts(Y,probe).tolist(),
                Zerror=z[-1]-z[0]-Y.integrate(a,end),Ztrap=z[-1]-z[0]-np.trapezoid(y,t),
                Eerror=e[-1]-e[0]+2*nu*Z.integrate(a,end),Et=e[-1]-e[0]+2*nu*np.trapezoid(z,t),
                Ferror=np.max(abs(F(t).sum(axis=0))),Yerror=np.max(abs(df[[f'Y{i}' for i in range(5)]].sum(axis=1).to_numpy()*scale**3-y)),
                div=df['div'].max(),divf=df.divf.max())

def run():
    rows=[history(p) for p in sorted(Path('data').glob('*.csv'))]
    # Homogeneous amplitude/viscosity transform as a clipping audit only.
    for stem,scale in [('mix_48_2',.1),('mix_64_1',.1),('long5half',.0005),('inv72half',.0005),('pulseA',.02),('pulseB',.02),('pulseBhalf',.02),('pulseC',.02),('deepA',.005),('deepB',.005),('deepBhalf',.005),('deepBshift',.005),('quickA',.005),('quickB',.005),('quickBhalf',.005),('quickBtime',.005),('quickC',.005)]:
        path=Path('data')/(stem+'.csv')
        if path.exists():rows.append(history(path,scale=scale))
    Path('histories.json').write_text(json.dumps(rows,default=lambda v:v.item(),indent=2,allow_nan=False)+'\n')
    pd.DataFrame([dict(name=x['name'],scale=x['scale'],**b) for x in rows for b in x['blocks']]).to_csv('blocks.csv',index=False)
    for r in rows:
        print(r['name'],r['scale'],round(r['peak'],4),[(b['J'],round(b['L'],6),round(b['delta'],6),'%.1g'%b['err1'],'%.1g'%b['err3']) for b in r['blocks'] if b['complete']])
if __name__=='__main__':run()
