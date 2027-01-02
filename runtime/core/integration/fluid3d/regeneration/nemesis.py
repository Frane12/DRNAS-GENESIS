"""Adversarial tests of receiver attribution. No driver is deleted from the trajectory."""
import numpy as np
from scipy.integrate import trapezoid

def relay(raw,labels,baseline=None):
    """Classify by the left endpoint only, then audit all four sign transitions."""
    m=raw[:,0,2]
    i=raw[:,0,1]
    fav=m>0
    receiver=labels['labels']==1
    old=fav[0] if baseline is None else baseline
    weights=labels['weights']
    # Common normalization from the complete Eulerian field, never re-fit by cohort.
    def compute(I,dI,t):
        out={}
        for name,ids in [('B',receiver),('old',receiver&old),('other',receiver&~old)]+[
                (a+b,receiver&(fav[0]==(a=='+'))&(fav[-1]==(b=='+')))
                for a in ('+','-') for b in ('+','-')]:
            w=weights*ids
            share=(m@w)/I
            rho=np.divide(m,i,out=np.zeros_like(m),where=i>0)
            # d( m / I ) = (dm - rho di)/I + (rho di - eta_local dI)/I.
            # Both terms are signed and include exactly one normalization.
            shape=(raw[:,1:,2]-rho[:,None,:]*raw[:,1:,1])@w/I[:,None]
            mix=(rho[:,None,:]*raw[:,1:,1])@w/I[:,None]-share[:,None]*dI/I[:,None]
            gain=shape+mix
            out[name]=dict(count=int(ids.sum()),share=share[[0,-1]],
                    pressure_first=gain[0,2],pressure_last=gain[-1,2],
                    pressure_shape=trapezoid(shape[:,2],x=t),
                    pressure_mix=trapezoid(mix[:,2],x=t),
                    physical=trapezoid(gain[:,:4].sum(axis=1),x=t),
                    projected=trapezoid(gain[:,-1],x=t),
                    switches=int(np.sum(fav[1:,ids]!=fav[:-1,ids])))
        return out
    return compute

def trials(rows,labels,archives,anchor):
    out={}
    for start,end in ((.375,.475),(.4,.475),(.425,.475),(.4,.5),(.4,None)):
        seq=[r for r in rows if r['t']>=start-1e-10 and
             (r['t']<=end+1e-10 if end else r['event']!=4)]
        if end is None:
            hit=next((i for i,r in enumerate(seq) if r['event']==3),None)
            if hit is None:continue
            seq=seq[:hit+1]
        if len(seq)<2 or abs(seq[0]['t']-start)>1e-9 or (end and abs(seq[-1]['t']-end)>1.e-9):continue
        samples=np.stack([archives[r['local_sha']] for r in seq])
        I=np.array([r['moments'][0][1] for r in seq])
        dI=np.array([r['moments'] for r in seq])[:,1:,1]
        t=np.array([r['t'] for r in seq])
        key=f'{round(start*1000)}-'+(str(round(end*1000)) if end else 'R3')
        out[key]=relay(samples,labels)(I,dI,t)
        if key=='400-475':
            out['fixed_ids']=relay(samples,labels,anchor)(I,dI,t)
    return out

def energy_gate(steps):
    t,h,prev,after,cost=np.array(steps).T
    if not np.all(np.isfinite(steps)) or min(cost)<=0 or min(h)<=0:
        raise ValueError('bad steps')
    bad=np.flatnonzero(after>=prev)
    defect=after-prev+cost
    peak=int(np.argmax(abs(defect)/cost))
    return dict(status='FAIL' if len(bad) else 'REFINE' if abs(defect[peak])>.01*cost[peak] else 'PASS',
                step_count=len(t),net=defect.sum(),viscous=cost.sum(),
                peak_t=t[peak],peak_relative=abs(defect[peak])/cost[peak])

def crossings(seq,archives,labels):
    """Classify resolved sign brackets. No inference between unobserved samples."""
    ids=labels['labels']==1
    rows=[r for r in seq if .4-1e-10<=r['t']<=.475+1e-10]
    v=np.stack([archives[r['local_sha']][:,:,ids] for r in rows])
    i,m=v[:,0,1],v[:,0,2]
    rho=np.divide(m,i,out=np.zeros_like(m),where=i>0)
    # I-weighted local shape derivative and its separate pressure share.
    A=v[:,1:,2]-rho[:,None,:]*v[:,1:,1]
    pressure=A[:,2]
    out={}
    for direction,mask in [('up',(m[:-1]<=0)&(m[1:]>0)),('down',(m[:-1]>0)&(m[1:]<=0))]:
        a=pressure[:-1][mask]
        b=pressure[1:][mask]
        out[direction]=dict(total=len(a),ids=int(np.any(mask,axis=0).sum()),
                            both_positive=int(np.sum((a>0)&(b>0))),
                            both_negative=int(np.sum((a<0)&(b<0))),
                            undecided=int(np.sum(a*b<=0)))
    return out

def hypotheses(d):
    # Numerical falsification on a finite panel only. Even a consistent trend
    # cannot promote a statement about R^3 to PASS.
    x=d.get('dense_trials',d['adversaries'])['400-475']
    events=d.get('dense_crossings',d['crossings'])['up']
    def gain(row):
        return row['share'][1]-row['share'][0]
    def test(reject):
        return 'FAIL' if reject else 'OPEN'
    b=x['B']
    return dict(B_growth_requires_old_positive_gain=test(gain(b)>0 and gain(x['old'])<0),
        B_growth_requires_positive_integrated_pressure=test(gain(b)>0 and
                    b['pressure_shape']+b['pressure_mix']<0),
        pressure_opposes_every_sampled_up_bracket=test(events['both_positive']>0),
        ratio_always_decreases=test('R2' in d['ledger'] and d['ledger']['R3']['trap']['direct']>
                                     d['ledger']['R2']['trap']['direct']),
        role_reversal_across_anchors=bool(all(gain(d['adversaries'][k]['old'])<0 and
                      gain(d['adversaries'][k]['other'])>0 for k in
                      ('375-475','400-475','425-475','fixed_ids'))))
