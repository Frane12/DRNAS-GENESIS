"""Read-only, solver-independent audit of the published concentration ledger."""
from pathlib import Path
import numpy as np
from scipy.integrate import simpson,trapezoid
import hashlib,gzip,sys,json
from math import sqrt,log
from concentration_certificate import certify

def require(condition,name):
    if not condition:raise ValueError(name)

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def close(a,b,eps=3.e-8):
    a,b=np.asarray(a),np.asarray(b)
    err=np.max(abs(a-b))/(1+np.max(abs(b)))
    require(np.isfinite(err) and err<eps,f'identity residual {err} exceeds {eps}')
    return float(err)

def basic(d):
    z=d['Z']
    m=d['M']
    eta=-3*sqrt(6)*d['T']/d['I']
    H=np.array(d['H'])
    spec=np.linalg.eigvalsh(H)
    require(min(spec)>0 and d['regular'] and abs(eta)<=1+1e-10,'rank or determinant')
    chi=3*np.prod(spec)**(1/3)/spec.sum()
    C=d['I']**(2/3)/z
    close([np.trace(d['kinetic']),np.trace(d['A']),m,d['eta'],d['chi'],d['P'],d['C'],d['F'],np.trace(d['K'])],
          [d['E'],2*z,2.e-4*z,eta,chi,spec.sum(),C,chi*max(0.,eta)**2,C])
    close(np.trace(d['K']),C)
    require(min(np.linalg.eigvalsh(d['K']))>=-1.e-10 and
            d['F']*C<=chi*min(C,13.5*d['C2'])+1e-8,'K or FC')
    require(d['C2']>=0 and 6*d['C2']<=C+1e-9,'middle branch')

def jet(d):
    basic(d)
    z,I,P=d['Z'],d['I'],d['P']
    H=np.array(d['H'])
    close(np.array(d['A'])+d['B']+d['W'],2*z*np.eye(3))
    close(np.sum(d['Ai'],axis=0),d['A'])
    require(d['mc']<=d['m']+1e-9 and d['m']<=2*z+1e-9,'determinant hierarchy')
    r=d['rates']
    require(set(r)==set('strain rotation pressure viscosity transport projected'.split()),'missing force')
    close(r['projected']['Z'],-4*d['T']-2.e-4*P)
    close(r['pressure']['Z'],0.)
    # For solenoidal u, S-hat is orthogonal to the Hessian at every mode.
    close(np.array(r['pressure']['H'])/P,0.)
    close(r['transport']['Z'],0.)
    close(r['viscosity']['Z'],-2.e-4*P)
    close(d['grad_error']/P,0.)
    close(d['full'],sum(d['cov']))
    require(d['cov'][-1]<=0,'diffusion')
    close(d['cov'][:3],[r[k]['logC'] for k in ('strain','rotation','pressure')])
    close(r['projected']['H'],sum(np.array(v['H']) for k,v in r.items() if k!='projected'))
    for v in r.values():
        logC=2*v['I']/(3*I)-v['Z']/z
        eta=-3*sqrt(6)*v['T']/I-d['eta']*v['I']/I
        dH=np.array(v['H'])
        # Differentiate determinant by replacing one column at a time.
        detp=0.
        for j in range(3):
            temp=H.copy()
            temp[:,j]=dH[:,j]
            detp+=np.linalg.det(temp)
        chi=d['chi']*(detp/(3*np.linalg.det(H))-np.trace(dH)/P)
        fp=chi*max(d['eta'],0)**2+2*d['chi']*max(d['eta'],0)*eta
        close(v['logC'],logC)
        close(np.trace(v['K']),v['C'])
        close(v['C'],d['C']*logC)
        close([v['eta'],v['chi'],v['F']],[eta,chi,fp])
        require((v['C2'] is None)==bool(d['tied']),'eigenblock')
    if 'pair' in d['zones']:
        pair=np.array(d['zones']['pair'])
        close(pair,pair.transpose(0,2,1,4,3))
        close(np.trace(pair.sum((1,2)),axis1=-2,axis2=-1),d['zones']['Z'])

def verify_lane(lane,d):
    rows=d['rows']
    clock=rows['clock']
    N,step=map(int,lane[1:].split('x'))
    require(d['lane']==lane and len(clock)>=22,'missing time')
    hits=[j for j,r in enumerate(clock) if r['event']]
    require(len(hits)==2 and hits[-1]==len(clock)-1 and clock[0]['t']==0,'events')
    regular=[r['t'] for r in clock if not r['event']]
    close(regular,np.arange(len(regular))*.025)
    close(clock[0]['E'],.5)
    close(clock[0]['Z'],4.89255963064659)
    for i,j in enumerate(hits):
        goal=clock[0]['Z']*2**(1+i)
        close(clock[j]['Z'],goal)
        require(clock[j]['event']==i+1 and max(a['Z'] for a in clock[:j])<goal,'record')
    for r in clock:
        require(r['N']==N,'different mesh')
        basic(r)
        close(sum(r['dyad']),r['Z'])
    bytime={r['t']:r['field_sha'] for r in clock}
    for parts in rows.values():
        for r in parts:
            require(bytime[r['t']]==r['field_sha'],'different state')
    require(len(rows['signed'])==len(rows['shape'])==len(clock),'missing measurements')
    for r,a,s in zip(clock,rows['shape'],rows['signed']):
        require(a['t']==r['t']==s['t'],'out of order')
        close(np.array(a['Ha'])+a['Hgeom'],r['H'])
        require(np.linalg.eigvalsh(a['Ha'])[0]>=0 and np.linalg.eigvalsh(a['Hgeom'])[0]>=-1e-8,'Gram split')
        close(3*np.cbrt(np.linalg.det(a['Ha']))/r['P'],r['chi_a'])
        close(r['Fa'],r['chi_a']*max(0,r['eta'])**2)
        require(r['Fa']<=r['F']+1e-9,'amplitude factor')
        close(s['r_plus'],r['C2']/r['C'])
        require(0<=s['p_plus']+s['p_minus']<=1.0000001 and s['eta_ceiling']>=r['eta']-1.e-8,'signed shape')
        close(s['logZ_rate'],(-4*r['T']-2e-4*r['P'])/r['Z'])
        close(s['logZ_rate'],r['C']*r['M']*(s['phi_over_Bdd']/54-s['W'])/1e-8)
        b=r['P']/(r['C']**2*r['Z'])
        w=1e-4*sqrt(r['C']/r['Z'])
        best=max(r['eta'],0)/(3*sqrt(6)*b)
        close([s['b'],s['w'],s['w_star']],[b,w,best])
        close(r['phi_over_Bdd'],max(r['eta'],0)**2/b,1e-11)
        close(r['W'],b*(w-best)**2+2*max(-r['eta'],0)*w/(3*sqrt(6)),1e-11)
        require(s['W']>=0,'square')
    jets=rows['full']
    expected=[r['t'] for r in clock if N<=96 or r['event'] or
              min(abs(r['t']-q) for q in (0.,.325,.4,.45,.475))<1e-10]
    close([r['t'] for r in jets],expected)
    for d0 in jets+rows['pad160']:
        require(d0['pad']>4*((N-1)//3),'pressure aliasing')
        jet(d0)
    close([r['t'] for r in rows['pressure']],expected)
    for j,p in zip(jets,rows['pressure']):
        require(p['pad']==j['pad'] and p['h2']>=j['Z']**2 and p['hw']>=0,'trace sampling')
        close(sum(p['eta_iso'].values()),0.)
        scale=sqrt(6)/(2*j['I'])
        require(p['eta_dev']['strain']+1e-8 >= scale*(1-abs(j['eta']))*p['h2'],'signed strain')
        for name,value in [('strain',-p['h2']),('rotation',p['hw']),('pressure',p['h2']-p['hw'])]:
            close(p['eta_iso'][name],scale*value)
            close(p['eta_iso'][name]+p['eta_dev'][name],j['rates'][name]['eta'])
    if N<=96:
        close([r['t'] for r in rows['renewal']],expected)
        for j,g in zip(jets,rows['renewal']):
            G=np.asarray(g['gram'])
            close(G,G.T)
            close(G[0,0],1.)
            require(np.linalg.eigvalsh(G)[0]>=-1e-10,'weighted Gram')
            q=np.r_[-np.array(g['fit']),1.]
            close(G[:4]@q,np.zeros(4))
            close(q@G@q,g['L2'])
            mat=sum(j['rates'][s]['eta'] for s in ('strain','rotation','pressure','viscosity'))
            actual=mat-3*j['eta']*(G[0,1:4]@q[1:4])
            require(actual**2<=9*(1-j['eta']**2)*g['L2']+1e-8,'rate sensitivity')
    if lane in ('N96x1','N64x1'):
        require(len(rows['jerk'])==len(rows['sixth'])==3,'companion controls')
        for d0,j in zip(rows['sixth'],rows['jerk']):
            require(d0['pad']>7*((N-1)//3) and j['t']==d0['t'],'seventh degree')
            close(d0['full'],d0['P6']+d0['viscous'])
            close(j['logC'],next(r for r in jets if r['t']==j['t'])['rates']['projected']['logC'])
    for k,(i,j) in enumerate([(0,hits[0]),hits]):
        seq=clock[i:j+1]
        def col(key):return np.array([r[key] for r in seq])
        t=col('t')
        require(min(np.diff(t))>0 and max(np.diff(col('E')))<0,'monotone clock')
        for method,rule in [('simpson',simpson),('trapezoid',trapezoid)]:
            v=d['table'][k][method]
            w=col('C')*col('M')
            mass=rule(w,x=t)
            close(mass,v['mass'],1e-11)
            close(rule(w*col('F'),x=t),v['weighted'],1e-11)
            close(v['ratio'],v['weighted']/mass)
            close(v['eta2'],rule(w*np.maximum(col('eta'),0)**2,x=t)/mass)
            close(v['chi'],rule(w*col('chi'),x=t)/mass)
            close(v['chi_a'],rule(w*col('chi_a'),x=t)/mass)
            close(v['square'],rule(w*col('W'),x=t),1e-13)
            close(v['gross'],rule(w*col('phi_over_Bdd'),x=t)/54,1e-13)
            close(v['ratio'],v['eta2']*v['chi_effective'])
            close(v['Fa_mass'],rule(w*col('Fa'),x=t),1e-11)
            close((v['gross']-v['square'])*1e8,log(2)+v['logZ_error'])
            if N<=96:
                jj=jets[i:j+1]
                actual=[r['rates']['projected'] for r in jj]
                slope=[(r['E']-jj[-1]['E'])*(r['F']*u['C']+r['C']*u['F']) for r,u in zip(jj,actual)]
                close(v['action_check'],(jj[0]['E']-jj[-1]['E'])*jj[0]['C']*jj[0]['F']+rule(slope,x=t),1e-11)
                R=v['renewal']
                close(R['D'],rule([(r['E']-jj[-1]['E'])**2*r['C']*r['chi']*
                      (1-r['eta']**2)*g['L2']/r['M'] for r,g in zip(jj,rows['renewal'][i:j+1])],x=t))
                close(R['B'],rule([(r['E']-jj[-1]['E'])*r['C']*max(0.,v0['chi']+
                      r['chi']*v0['logC']) for r,v0 in zip(jj,actual)],x=t))
                close(R['A']+R['B']+R['correction']+6*sqrt(R['D']*R['upper']),R['upper'])
                v=d['precise'][k][method]
                close(R['J'],v['weighted'],1e-11)
                close(v['mass'],rule([r['M']*r['C'] for r in jj],x=t),1e-11)
                close(v['weighted'],rule([r['M']*r['C']*r['F'] for r in jj],x=t),1e-11)
                close(v['projected'],rule([r['logC'] for r in actual],x=t))
                close(v['cov'],rule([r['cov'] for r in jj],x=t,axis=0))
                close(v['dlog'],log(jj[-1]['C']/jj[0]['C']))
                close(v['difference'],v['full']-v['projected'])
                close(v['full'],sum(v['cov']))
    return len(clock),len(jets)

def adversaries(data):
    panel=data['panel']
    require(data['status']=='REFINE' and len(panel)==7,'phase search')
    ref=panel[0]['rows'][0]
    scores=[]
    for j,d in enumerate(panel):
        require((d['id'],d['seed'])==(j,45300+j) and d['tail']>0,'seed')
        rows=[r for r in d['rows'] if abs(40*r['t']-round(40*r['t']))<1e-9]
        close([r['t'] for r in rows],np.arange(13)/40)
        close([rows[0]['E'],rows[0]['Z']],[.5,4.89255963064659])
        a=np.array([[r[k]/ref[k] for k in ('C','chi','eta')] for r in rows])
        v=np.maximum(a.min(axis=1),0)
        scores.append(float((v[0]+v[-1]+2*sum(v[1:-1]))/24))
        close(scores[-1],d['score'],1e-11)
    require(data['winner']==int(np.argmax(scores)),'ranking')
    return data['winner']

def controller(reg,hits):
    for n in ('64','96','128','144','160'):
        refine=False
        for a,b in zip(hits['N'+n+'x1'],hits['N'+n+'x2']):
            x,y=[r['rates']['projected']['logC'] for r in (a,b)]
            change=max(abs(a[k]-b[k])/(1+abs(b[k])) for k in ('t','C','F','chi','eta'))
            refine |= x*y<=0 or abs(x-y)>1.e-3*(1+abs(y)) or change>1.e-4
        require(reg['controls'][n]==refine and (not refine or 'N'+n+'x4' in hits),'time refinement '+n)

def stages(data,rows):
    hits=[r for r in rows if r['event']]
    require(data['fields']==[r['field_sha'] for r in hits] and data['end_error']<=1e-11,'RK trajectory')
    a=np.asarray(data['stages'])
    require(a.shape[1]==39 and a.shape[0]%4==0,'RK shape')
    t,h,idx=a[:,:3].T
    close(idx,np.arange(len(h))%4)
    require(min(h)>0 and max(h)<=.0050000001,'RK time step')
    close(t,np.repeat(t[::4],4))
    close(h,np.repeat(h[::4],4))
    close(np.r_[t[::4],hits[-1]['t']],np.r_[hits[0]['t'],t[::4]+h[::4]])
    weights=h*np.array([1,2,2,1])[idx.astype(int)]/6
    A,W,pressure,correction=a[:,3:].reshape(-1,4,3,3).transpose(1,0,2,3)
    def integ(f):return np.tensordot(weights,f,axes=1)
    close(pressure.trace(axis1=1,axis2=2),0.)
    cost=integ(A)*1e-4
    rem=correction.sum(axis=0)
    dK=np.subtract(hits[1]['kinetic'],hits[0]['kinetic'])
    rhs=cost.trace()*np.eye(3)+dK-integ(pressure)-integ(W)*1e-4-rem
    close(cost,rhs,1e-12)
    fraction=1e-4*integ(3*np.cbrt(np.linalg.det(A)))/cost.trace()
    close(fraction,.83777,4e-6)
    close(rem.trace(),-1.10e-8,1.e-10)
    return dict(steps=len(a)//4,terminal_mode_error=data['end_error'],Dm_Dvis=float(fraction),
                trace_correction=float(rem.trace()),tensor_error=float(np.max(abs(cost-rhs))))

def verify(folder):
    reg=json.loads((folder/'registry.json').read_text())
    require(reg['schema']=='CONCENTRATION_1' and not reg['proof'] and reg['regularity']=='OPEN','scope')
    for path,h in reg['source'].items():
        require(digest(Path(__file__).resolve().parents[4]/path)==h,'source '+path)
    for path,h in reg['hashes'].items():
        require(digest(folder/path)==h,'evidence '+path)
    require(json.loads((folder/'constant.json').read_text())==certify(),'rational certificate')
    require({f'N{n}x{s}' for n in (64,96,128,144,160) for s in (1,2)}<=set(reg['lanes']),'panel')
    winner=adversaries(json.loads((folder/'nemesis.json').read_text()))
    hits={}
    nodes=jets=0
    values={}
    for lane,meta in reg['lanes'].items():
        p=folder/(lane+'.json.gz')
        require(digest(p)==meta['sha256'],'archive '+lane)
        d=json.loads(gzip.decompress(p.read_bytes()))
        n,m=verify_lane(lane,d)
        nodes+=n
        jets+=m
        hits[lane]=[r for r in d['rows']['full'] if r['event']]
        last=d['rows']['full'][-1]
        close([meta['nodes'],meta['jets'],meta['tail'],meta['full'],meta['projected']],
              [n,m,last['tail'],last['full'],last['rates']['projected']['logC']])
        require(meta['status']=='REFINE' if last['tail']>.01 else True,'tail')
        if lane=='N96x1':
            r=d['precise']
            for k,(a,b) in enumerate([(0.0010161,0.00014337),(.0022506,.00009897)]):
                v=r[k]['simpson']
                close(v['mass'],a,6e-8)
                close(v['weighted'],b,6e-9)
            v=r[1]['simpson']
            close(v['difference'],.04917,1.e-5)
            close(v['projected'],.142765,1.e-5)
            close(last['C'],3.47058,2.e-6)
            close(last['full'],.7028,5e-5)
            close(last['rates']['projected']['logC'],.1158,5e-5)
            sixth=d['rows']['sixth']
            close(sixth[1]['P6'],-35.29,1.5e-4)
            close(sixth[2]['P6'],1046.95,6.e-6)
            close(v['dK'],[-.01987495,.00564019,.01355394],1e-7)
            require(len(d['rows']['pad160'])==1,'pad control')
            values=dict(gap=v['difference'],P6=sixth[2]['P6'],
                        RK4=stages(json.loads((folder/'stages.json').read_text()),d['rows']['clock']),
                        pad_gap=abs(last['full']-d['rows']['pad160'][0]['full']))
    controller(reg,hits)
    return dict(status='PASS',phase_winner=winner,nodes=nodes,full_jets=jets,reference96=values,
                scope='archived tensor balances, PDF targets and algebraic constants',
                regularity='OPEN',proof_global=False)

if __name__=='__main__':
    try:out=verify(Path(sys.argv[1]))
    except (ValueError,TypeError,ArithmeticError,KeyError,IndexError,OSError) as exc:
        out=dict(status='FAIL',error=str(exc),regularity='OPEN',proof_global=False)
    Path(sys.argv[2]).write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(out)
    sys.exit(out['status']!='PASS')
