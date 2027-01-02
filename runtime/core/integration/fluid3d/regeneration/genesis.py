"""Energy-window compensation. Integrate the positive part of an affine segment exactly."""
import numpy as np
from balance import groups

def positive(x,y):
    # Return integral over [0,1] of the positive part of (1-s)x+s y.
    if min(x,y)>=0:return (x+y)/2
    if max(x,y)<=0:return 0.
    return max(x,y)**2/(2*abs(x-y))

def envelope(rows):
    # Backwards finite-interval energy coordinate u=E(t)-E(end).
    t=np.array([r['t'] for r in rows])
    q=np.array([r['Q'] for r in rows])
    u=np.array([r['E']-rows[-1]['E'] for r in rows])
    if not np.all(np.diff(u)<0) or not np.all(np.diff(t)>0):raise ValueError('energy clock')
    rates=np.array([r['R'] for r in rows])
    channels=np.diff(t)[:,None]*(rates[1:]+rates[:-1])/2
    correction=np.diff(q)-channels.sum(axis=1)
    # No silent redistribution of the time quadrature defect to pressure.
    paths=np.cumsum(np.vstack([np.zeros(7),np.column_stack([channels,correction])]),axis=0)
    if np.max(abs(paths.sum(axis=1)-(q-q[0])))>1e-10:raise ValueError('broken primitive')
    u=u[::-1]
    q=q[::-1]
    paths=paths[::-1]
    cost=(u[1:]+u[:-1])/2
    A=u[-1]*q[-1]
    J=np.diff(u)@((q[1:]+q[:-1])/2)
    point=A+cost@np.maximum(q[:-1]-q[1:],0)
    split=A+cost@np.maximum(-np.diff(paths,axis=0),0).sum(axis=1)
    def lag(delta):
        # Extend by a constant before the left endpoint (u>u0).
        knots=np.unique(np.r_[u,delta*u])
        dif=np.array([np.interp(knots,u,f)-np.interp(knots/delta,u,f) for f in paths.T])
        net=dif.sum(axis=0)
        physical=dif[:5].sum(axis=0)
        pressure=dif[2]
        other=physical-pressure
        def pos(y):
            return sum(h*positive(a,b) for h,a,b in zip(np.diff(knots),y,y[1:]))/(1-delta)
        signed=np.diff(knots)@((net[:-1]+net[1:])/2)/(1-delta)
        # Exact positive overlap of opposite-signed window work.
        cancel=pos(pressure)+pos(other)-pos(physical)
        return dict(delta=delta,signed=A+signed,upper=A+pos(net),lower=A-pos(-net),
                    physical=A+pos(physical),opposition=cancel,
                    without_pressure=A+pos(other),projection=pos(dif[5]),error=pos(dif[6]),
                    channel_clip=A+sum(pos(y) for y in dif))
    horizons=[lag(a) for a in (.5,.25,.0625)]
    return dict(J=J,start=A,point=point,split=split,horizons=horizons,
                signed_work=cost@(-np.diff(paths,axis=0)),correction_L1=cost@abs(correction[::-1]))

def analyze(sequence):
    return {key:envelope(seg) for key,seg in groups([r['derived'] for r in sequence])}
