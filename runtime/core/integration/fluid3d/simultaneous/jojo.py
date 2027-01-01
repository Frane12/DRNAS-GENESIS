"""Event times are sampled nodes. Signed balances describe contributions, not causality."""
import numpy as np
from .experiments import ROLES,DT,H,BETA
from .flow import need

TRACE = lambda A: np.trace(A,axis1=-2,axis2=-1)


def channels(data,lo=2,hi=7):
    G = data['storage'][:,1,lo:hi].sum(1)
    response = data['rates'][:,4:,lo:hi].sum((1,2))
    return G,response


def leg(d,lo,hi,i,j):
    m = d['storage']
    change = m[j,1,lo:hi].sum(0)-m[i,1,lo:hi].sum(0)
    work = d['work'][j]-d['work'][i]
    parts = work[4:,lo:hi].sum(1)
    eig,Q = np.linalg.eigh(m[i,1,lo:hi].sum(0))
    return dict(times=d['t'][[i,j]],elapsed=float(d['t'][j]-d['t'][i]),
                delta_G=change,delta_Z=float(TRACE(change)),work=parts,signed=TRACE(parts),
                principal_start=eig,basis_start=Q,work_in_start_frame=Q.T@parts@Q,
                viscous_cost=float(-TRACE(parts[2])),energy_cost=float(-TRACE(work[2]).sum()),
                residual=float(np.max(abs(change-parts.sum(0)))),
                parcel_total_Z_change=d['parcel_Z'][j]-d['parcel_Z'][i],
                material_points=d['particles'][[i,j]],omega_before_after=d['omega'][[i,j]],
                point_production=d['production'][[i,j]],peak_path_ends=d['peak'][[i,j]],
                peak_change=float(d['peak_w2'][j]-d['peak_w2'][i]))


def cycles(z,scale):
    """Separate an endpoint rise, a completed later peak, and a record recross."""
    maxima = [0] if z[1]<z[0] else []
    maxima.extend((np.flatnonzero((z[1:-1]>=z[:-2])&(z[1:-1]>z[2:]))+1).tolist())
    for count,p in enumerate(maxima):
        closed = count+1<len(maxima)
        end = maxima[count+1] if closed else len(z)-1
        low = p+int(np.argmin(z[p:end+1]))
        fall = z[p]-z[low]
        if fall<=max(.01*z[p],1.e-6*scale) or low==end:
            continue
        def first(level):
            found = np.flatnonzero(z[low:end+1]>=level)
            return low+int(found[0]) if len(found) else None
        yield dict(peak=p,trough=low,end=end,completed_peak=closed,
                   recross=first(z[p]),record=first(np.max(z[:p+1])),
                   fraction=float((z[end]-z[low])/fall))


def track(d):
    mass = TRACE(d['storage'][:,1])
    scale = mass[0].sum()
    events = []
    bins = [('total',0,7),('high',2,7)]+[(f'band_{i}',i,i+1) for i in range(7)]
    for name,lo,hi in bins:
        G,R = channels(d,lo,hi)
        z = TRACE(G)
        for event in cycles(z,scale):
            i,j = event['peak'],event['trough']
            last = event['recross'] if event['recross'] is not None else event['end']
            events.append(dict(receiver=name,kind='cycle',**event,values=z[[i,j,last]],
                               drop=leg(d,lo,hi,i,j),repair=leg(d,lo,hi,j,last)))
        level = max(z[0],.01*scale)
        start = 0
        while level>0 and 2*level<=z.max():
            level *= 2
            j = int(np.argmax(z>=level))
            events.append(dict(receiver=name,kind='record',level=float(level),index=j,
                               balance=leg(d,lo,hi,start,j)))
            start = j
        eig,V = np.linalg.eigh(G)
        valid = (eig[:,2]-eig[:,1])>np.maximum(.001*z,1.e-7*scale)
        # Compare lines, not signs of individual eigenvectors. Break on degeneracy.
        start = 0
        for j in range(1,len(z)):
            if not (valid[start] and valid[j]):
                start = j
                continue
            e,f = V[start,:,2],V[j,:,2]
            cosine = abs(float(e@f))
            if cosine<np.sqrt(.5):
                # Exact finite difference split into change at fixed e, then turn at final G.
                gain = float(e@(G[j]-G[start])@e)
                turn = float(f@G[j]@f-e@G[j]@e)
                events.append(dict(receiver=name,kind='turn',index=j,cosine=cosine,
                                   fixed=gain,rotation=turn,line_before=e,line_after=f,
                                   balance=leg(d,lo,hi,start,j)))
                start = j
    dominant = mass.argmax(1)
    for j in np.flatnonzero(np.diff(dominant))+1:
        a,b = int(dominant[j-1]),int(dominant[j])
        events.append(dict(kind='scale',index=int(j),before=a,after=b,
                           loss=leg(d,a,a+1,j-1,j),gain=leg(d,b,b+1,j-1,j)))
    return events


def aligned(lanes):
    need(set(lanes)==set(ROLES),'missing paired trajectory')
    out = {}
    t = lanes['base']['t']
    for k in ROLES:
        stride = 2 if k=='time' else 1
        d = {name:v[::stride] for name,v in lanes[k].items()}
        need(np.array_equal(d['t'],t),'unmatched physical time')
        out[k] = d
    return out


def certain(x):
    """Paired empirical band. No claim of rigorous discretization error."""
    x = np.asarray(x)
    return x.min(0)>np.ptp(x,axis=0)+64*np.finfo(float).eps*np.maximum(1.,abs(x).max(0))


def witnesses(lanes,events):
    traces = list(aligned(lanes).values())
    high = np.stack([TRACE(channels(d)[0]) for d in traces])
    energy = np.stack([TRACE(d['storage'][:,0]).sum(1) for d in traces])
    response = np.stack([d['rates'][:,4:].sum(1) for d in traces])
    total = TRACE(response).sum(2)
    incoming = TRACE(response[:,:,2:]).sum(2)
    findings = {}
    mask = certain(-total)&certain(incoming)
    if mask.any():
        i = int(np.argmax(np.where(mask,incoming.min(0),-np.inf)))
        findings['refeed'] = dict(index=i,t=float(traces[0]['t'][i]),total=total[:,i],high=incoming[:,i])
    # One physical direction, chosen on the base, evaluated unchanged on both controls.
    _,axes = np.linalg.eigh(response[0])
    direction = axes[...,2]
    directional = np.einsum('tmi,ktmij,tmj->ktm',direction,response,direction)
    mask = certain(-TRACE(response))&certain(directional)
    if mask.any():
        i,m = np.unravel_index(np.where(mask,directional.min(0),-np.inf).argmax(),mask.shape)
        findings['direction'] = dict(index=int(i),band=int(m),direction=direction[i,m],
             t=float(traces[0]['t'][i]),trace=TRACE(response[:,i,m]),gain=directional[:,i,m])
    for event in events:
        if event.get('receiver')!='high' or event['kind']!='cycle' or event['recross'] is None:
            continue
        p,l = event['peak'],event['trough']
        if not certain(high[:,p]-high[:,l]):
            continue
        for j in range(event['recross'],event['end']+1):
            if certain(high[:,j]-high[:,p]) and certain(energy[:,p]-energy[:,j]):
                findings['recross'] = dict(index=j,peak=p,trough=l,t=float(traces[0]['t'][j]),
                    high=high[:,[p,l,j]],energy=energy[:,[p,l,j]],
                    total_Z=[TRACE(r['storage'][[p,l,j],1]).sum(1) for r in traces],
                    repair=[leg(r,2,7,l,j) for r in traces])
                break
        if 'recross' in findings:
            break
    # Finite, ordered records in distinct successively higher bands. No overlapping tail sum.
    z = np.stack([TRACE(d['storage'][:,1]) for d in traces])
    floors = np.maximum(2*z[:,0],.02*z[:,0].sum(1,keepdims=True))
    chain = []
    for m in range(2,7):
        hits = np.flatnonzero(certain(z[:,:,m]-floors[:,m,None]))
        if len(hits) and (not chain or hits[0]>chain[-1]['index']):
            i = int(hits[0])
            chain.append(dict(band=m,index=i,t=float(traces[0]['t'][i]),Z=z[:,i,m],
                              threshold=floors[:,m],work=[leg(r,m,m+1,0,i) for r in traces]))
    if len(chain)>=2:
        findings['ladder'] = dict(index=chain[-1]['index'],records=chain)
    # A second recross must be separated by a new trough on this very path.
    if 'recross' in findings:
        first = findings['recross']['index']
        for event in events:
            if (event.get('receiver')=='high' and event['kind']=='cycle'
                    and event['peak']>first and event['recross'] is not None):
                i,l,j = (event[k] for k in ('peak','trough','recross'))
                if certain(high[:,i]-high[:,l]) and certain(high[:,j]-high[:,i]):
                    findings['repeat'] = dict(index=j,first=first,second=[i,l,j],values=high[:,[i,l,j]])
                    break
    return findings


def windows(lanes,events,findings,target):
    """Prioritize event boundaries. Only these nodes receive full spatial reconstruction."""
    d = lanes['base']
    indices = [0,len(d['t'])-1]
    if target in findings:
        indices.append(findings[target]['index'])
    for e in events:
        if e['kind']=='cycle' and e['receiver']=='high':
            indices.extend([e['trough'],e['recross'] if e['recross'] is not None else e['end']])
            break
    indices.extend(v['index'] for v in findings.values())
    indices.append(int(np.argmax(abs(np.diff(d['derivatives'][:,1]))))+1)
    return sorted(list(dict.fromkeys(indices))[:5])


def scores(lanes,free):
    """Free paths use earlier predictions only. One-step scores use the actual left state."""
    out = {}
    pred = {k:np.asarray(p) for k,p in free['predictions'].items()}
    for key,d in aligned(lanes).items():
        dz,dd = d['derivatives'][::2].T
        z = TRACE(d['storage'][::2,1]).sum(1)
        need(len(z)==len(pred['R0']) and np.allclose(d['t'][::2],np.arange(len(z))*H),
             'invalid forecast clock')
        y = np.diff(dz)/(H*(2*z[:-1])**2)
        r0 = dd[:-1]/(2*z[:-1])**2
        slope = r0+BETA*np.r_[0.,np.diff(dd[:-1])]/(2*z[:-1])**2
        def error(x,t):
            return float(np.linalg.norm(x-t)/max(np.linalg.norm(t),np.finfo(float).eps))
        out[key] = {m:dict(one_step=error(one,y),free_Z=error(pred[m][1:,0],z[1:]),
                          free_rate=error(pred[m][1:,1],dz[1:]),positive=bool((pred[m][:,0]>0).all()))
                    for m,one in [('R0',r0),('slope',slope)]}
    gains = {measure:np.array([entry['R0'][measure]-entry['slope'][measure] for entry in out.values()])
             for measure in ('one_step','free_Z','free_rate')}
    passed = all(certain(g) for g in gains.values()) and all(v['slope']['positive'] for v in out.values())
    return dict(errors=out,gains=gains,beats_baseline=bool(passed))
