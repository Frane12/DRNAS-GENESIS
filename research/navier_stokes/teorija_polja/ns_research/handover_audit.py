"""Read-only checks, independent of the integration and analysis modules. No C++ needed."""
from fractions import Fraction as F
import gzip
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
from scipy.integrate import simpson

BASE='58677584b1938d93365bf26280a857f9d0262ffa'
HERE=Path(__file__).resolve().parent
W=HERE.parent/'sustavi_4_0/systems_adversarial/worst_three_axis'
C=HERE.parents[3]/'runtime/core/integration/fluid3d/handover'
E=np.array([-.25489884,.45652860,.85241317])
E/=np.linalg.norm(E)
CASES={'K5-80':21,'K5-112':21,'K5-144':21,'K5-80-half':41,'K8':7,'K12':5,'K16':5}


def need(test,where):
    if not test:
        raise ValueError(f'REFINE {where}')


def sha(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def read(p):
    with gzip.open(p) as f:
        return json.load(f)


def rows(folder):
    return [read(p) for p in sorted(folder.glob('*.json.gz'))]


def peak(a):
    return np.max(np.abs(a))


def check_nodes(data):
    defects=[]
    for d in data:
        z=d['zone']
        A=lambda name:np.asarray(z[name])
        G=A('G')
        rate=A('rate')
        total=np.sum(rate,axis=0)
        euler=A('stretch')+A('visc')+A('projection')+A('mask')+A('quadrature')
        direct=A('radial')+A('turn')+A('mask')+A('quadrature')
        mark=d['marker']
        w=np.array(mark['w'])
        m=d['solve']
        visc=-A('D')+A('exchange').sum(0)+A('diffusion_defect')
        defects.extend([peak(G.sum(0)-d['G']),abs(np.trace(G.sum(0))-m['Z']),
                        peak(euler-rate),peak(direct-rate),peak(total-d['rate']),
                        peak(A('axes').sum((1,2))-A('P')),abs(A('P').sum()-d['P']),
                        peak(A('exchange')+A('exchange').T),peak(visc-np.trace(A('visc'),axis1=1,axis2=2)),
                        peak(np.trace(A('turn'),axis1=1,axis2=2)),abs(np.trace(total)-d['P']+d['D']),
                        peak(np.linalg.eigvalsh(total)-d['eigen']),abs(w@mark['A']@w-mark['P']),
                        abs(A('volume').sum()-1),abs(E@total@E-d['directional_rate'])])
        need(np.isfinite(defects).all() and G.shape==(3,3,3) and np.min(np.linalg.eigvalsh(G))>=-1e-11,
             'zone ledger')
    need(max(defects)<1e-7,'node closure')
    return max(defects)


def check_full(d):
    pressure=d['pressure']
    B=np.array(pressure['links'])
    terms=d['terms']
    R=d['reaction']
    K=d['energy']
    summed=sum(np.array(v) for v in terms.values())
    parts=sum(np.array(K[t]) for t in ('pressure','projection','visc','mask','quadrature'))
    checks=[peak(parts-K['rate']),peak(summed+np.array(d['mask'])+d['quadrature']-d['rate_P']),
            abs(summed.sum()-d['Pdot']),abs(d['Pdot']-d['Ddot']-d['Zdd']),
            peak(B.sum((0,2))-pressure['sum']),peak(B.sum((0,2))[:,0]-terms['pressure']),
            peak(B.sum((0,2))[:,2]-R['turn']),peak(np.array(R['iso'])+R['dev']-terms['pressure']),
            peak(np.array(R['geometry'])+R['longitudinal']-terms['geometry']),
            peak(np.array(d['pressure_axes']).sum((1,2))-terms['pressure']),
            abs(.0002*np.sum(d['cross_transport'])-d['plus_2nu_T'])]
    for name in ('nearest_to_marker','omega_peak'):
        p=d[name]
        A,H,w=np.array(p['A']),np.array(p['H']),np.array(p['w'])
        checks.extend([peak(A-np.array(p['S'])-p['Omega']),peak(H-H.T),
                       abs(np.trace(H)+np.trace(A@A)),abs(w@H@w+p['pressure']),
                       peak(w-np.array([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])),
                       peak(np.array(p['Dw'])-A@w-p['diffusion']-np.array(p['r']))])
        if w@w>0:
            checks.append(abs(p['tilt']+2*np.cross(w,A@w)@np.cross(w,H@w)/(w@w))/
                          max(1,abs(p['tilt'])))
    if 'history' in pressure:
        checks.append(peak(np.array(pressure['history']).sum((0,2))+pressure['remainder']-pressure['sum']))
    need(B.shape==(3,3,2,3) and max(checks)<1e-6 and np.isfinite(checks).all(),'padded identities')
    return max(checks)


def metrics(data):
    j=len(data)//2
    z=lambda key:np.array([d['zone'][key] for d in data])
    t=np.array([d['solve']['t'] for d in data])
    m=lambda key:np.array([d['solve'][key] for d in data])
    P=np.array([d['P'] for d in data])
    l=m('ledger')
    diff=z('G')[-1]-z('G')[j]
    az=E@diff@E
    delta=sum(az)
    extra=l[-1,1]-l[j,1]-(t[-1]-t[j])*P[j]
    samples=t[j:]
    def integrate(key):
        return simpson(z(key)[j:],x=samples,axis=0)
    parts={name:E@integrate(name)@E for name in
           ['stretch','visc','projection','mask','quadrature','radial','turn','rate']}
    region=z('P')[j:]
    adjusted=simpson(region-region[0],x=samples,axis=0)
    q=[d for d in data if .05-1e-12<=d['solve']['t']<=.50+1e-12]
    # The trace-only predictor assumes isotropy in the missing two degrees of freedom.
    iso=(m('Z')[-1]-m('Z')[j])/3
    return dict(ratio=m('Z')[-1]/m('Z')[0],tail=m('tail')[-1],directed=delta,
                zonal=az,zone_spectrum=np.linalg.eigvalsh(diff),isotropic=iso,
                diagonal_only=np.diag(diff.sum(0))@(E*E),extra=extra,extra_by_zone=adjusted,
                extra_error=extra-sum(adjusted),oriented_terms=parts,time_residual=az-parts['rate'],
                nodes=len(q),braked_spd=sum(d['marker']['P']<0<d['eigen'][0] for d in q),
                minimum=min(d['eigen'][0] for d in q),highest_marker=max(d['marker']['P'] for d in q),
                E_defect=peak(m('E')-m('E')[0]+.0002*l[:,0]),
                Z_defect=peak(m('Z')-m('Z')[0]-l[:,1]+l[:,2]))


def comparison(archive,data,N):
    old=archive[f'fine/opt09_N{N}.json']['rows']
    discrepancy=[]
    for i,d in enumerate(data):
        ref=old[i]
        m=d['solve']
        need(abs(ref['t']-m['t'])<1e-12 and ('marker_P' in ref),'comparison clock')
        discrepancy+= [abs(m['Z']-ref['Z']),abs(m['E']-ref['E']),abs(d['P']-ref['P']),
                       peak(np.array(d['rate'])-ref['directional_rate']),peak(np.array(d['G'])-ref['G']),
                       abs(d['marker']['P']-ref['marker_P']),peak(np.array(m['ledger'])-ref['ledger'])]
        if 2<=i<=20:
            need(ref['marker_P']<0 and np.linalg.eigvalsh(ref['directional_rate'])[0]>0,
                 f'archived sign {N}/{i}')
    need(len(data)==21 and max(discrepancy)<1e-7,'reference replay')
    return max(discrepancy)


def rational():
    # R=2 (w x s).(-w x Hw)/m and the single signed source accounting, exact integers.
    cross=lambda v,w:[v[(i+1)%3]*w[(i+2)%3]-v[(i+2)%3]*w[(i+1)%3] for i in range(3)]
    dot=lambda v,w:sum(a*b for a,b in zip(v,w))
    count=0
    for i in range(-9,10):
        for j in range(-9,10):
            w=[i,1,j];s=[i*j-1,j+1,i+3];h=[i+j,i-3,1-j]
            m=dot(w,w)
            a=F(dot(w,s),m)
            need(-2*dot([b-a*c for b,c in zip(s,w)],h)==-2*F(dot(cross(w,s),cross(w,h)),m),
                 'torque polynomial')
            count+=1
    # Finite partial sums at the critical obstruction R_j/M_j = 2^{-j}.
    for n in range(1,65):
        need(sum(F(1,2**j) for j in range(1,n+1))==1-F(1,2**n),'summability')
    return dict(torque_cases=count,finite_series=64,scope='algebra only')


def snapshot(path,n,d):
    """No CORE imports. Rebuild the physical velocity gradient from the half-space."""
    from scipy import fft
    need(sha(path)==d['solve']['sha256'],'checkpoint binding')
    with np.load(path,allow_pickle=False) as data:
        coef=data['u']
        pos=data['x'][0]%(2*np.pi)
    K=(n-1)//3
    r=list(range(K+1))+list(range(-K,0))
    k=np.meshgrid(r,r,range(K+1),indexing='ij')
    modes=np.stack(k).reshape(3,-1)
    def real(b):
        hat=np.zeros((n,n,n//2+1),complex)
        hat[tuple(modes)]=b
        return fft.irfftn(hat,s=(n,n,n),norm='forward')
    f=real(coef[3])
    def ramp(x):
        y=x.clip(0,1)
        return 3*y*y-2*y*y*y
    c=ramp((f-.72)/.25)
    b=ramp((f-.24)/.42)
    masks=[c,b-c,1-b]
    A=np.array([[real(1j*wave*u) for wave in modes] for u in coef[:3]])
    w=np.stack([A[2,1]-A[1,2],A[0,2]-A[2,0],A[1,0]-A[0,1]])
    P=np.einsum('i...,ij...,j...->...',w,A,w)
    e=np.einsum('i,i...->...',E,w)
    G=np.array(d['zone']['G'])
    residual=max(peak(np.array([np.mean(m*P) for m in masks])-d['zone']['P']),
                 peak(np.array([np.mean(m*e*e)/2 for m in masks])-E@G@E),
                 peak(np.trace(A,axis1=0,axis2=1)),peak(pos-d['marker']['x']))
    need(residual<1e-8,'independent checkpoint')
    return residual


def pressure_record(root,name):
    data=rows(root/name/'feedback')
    count=41 if name.endswith('half') else 21
    need(len(data)==count,'record length')
    m=(count-1)//2
    t=np.array([v['t'] for v in data])
    need(peak(t-np.linspace(0,.5,count))<1e-12,'record clock')
    dt=t[1]
    memory=np.array([v['mean'] for v in data])
    density=np.array([v['source_mean'] for v in data])
    impulses=dt*(density[1:]+density[:-1])/2
    predicted=np.zeros((count,2))
    predicted[1:m+1,0]=np.cumsum(impulses[:m])
    predicted[m:,0]=predicted[m,0]
    predicted[m+1:,1]=np.cumsum(impulses[m:])
    need(peak(memory-predicted)<1e-9 and not np.any(memory[:m+1,1]),'old/fresh accounting')
    norm2=np.array([v['norm'] for v in data])
    need(np.max(np.diff(norm2[m:,0]))<1e-8,'unforced old cohort')
    w=np.tile([2.,4.],m//2+1)[:m+1]
    w[0]=w[-1]=1.
    z=np.array([v['matrix'] for v in data])[m:]
    weighted=np.einsum('t,tijk->ijk',w*(.5-t[m:])*dt/3,z)
    registry=json.loads((root/'registry.json').read_text())['feedback'][name]
    need(peak(weighted-registry['weighted'])<1e-8,'Simpson signed feedback')
    return dict(core=weighted[:,0].sum(1),total=weighted[:,0].sum(),mean_error=peak(memory-predicted))


def zones_check(root):
    book=json.loads((root/'registry.json').read_text())
    for name in ('K5-80','K5-112','K5-144','K5-80-half'):
        folder=root/name/'particles'
        with np.load(folder/'000.npz') as data:
            x=data['x']
        label=np.prod(np.cos((x[1:]-x[0])/2)**8,axis=1)
        mu=np.zeros_like(label)
        for sign,l,h in [(1,.24,.66),(-1,.72,.97)]:
            v=((label-l)/(h-l)).clip(0,1)
            mu+=sign*(3-2*v)*v**2
        for i,j in [(10,14),(10,20),(14,20)]:
            left=np.load(folder/f'{i:03}.npz')['P'][1:]
            right=np.load(folder/f'{j:03}.npz')['P'][1:]
            inc=(right-left)*mu*(1.2/np.pi)**3
            signed=np.array([[np.mean(inc*((left>0)==a)*((right>0)==b)) for b in (0,1)] for a in (0,1)])
            estimate=book['cohorts'][name][f'{i}-{j}']['estimate']
            need(peak(signed-estimate)<1e-10,'particle attribution')
    need(book['regularity']=='OPEN' and not book['proof'],'registry scope')
    d=read(root/'K5-112/reconstruction.json.gz')
    need(len(d['comparison'])==21 and peak(d['comparison'])<1e-8,'stage replay')
    rank=read(root/'nemesis/rank.json.gz')
    need(len(rank['scores'])==10,'incomplete challenges')
    for key,leader in rank['leaders'].items():
        actual=rank['scores'][leader][key]
        need(all(q[key]<=actual for q in rank['scores'].values()),'challenger rank')
    for name in rank['scores']:
        panel=read(root/'nemesis'/(name+'.json.gz'))
        need(sha(root/'nemesis'/(name+'.npz'))==panel['field'] and
             abs(panel['rows'][0]['E']-.5)<1e-11 and abs(panel['rows'][0]['Z']-4.89255963064659)<1e-11,
             'challenger equality')
    for k in (1,2,3):
        data=read(root/f'packet-{k}.json.gz')
        need(data['meta']['box']==k and data['cutoff']==13 and abs(data['dx']-np.pi/20)<1e-14,
             'box scale')


def material_prices(root):
    data=json.loads((root/'bounds.json').read_text())
    need(set(data['premises'])==set(('unforced_smooth_R3 energy_equality advection_diffusion_contraction '
        'complete_spectrum same_terminal_masks disjoint_in_time_across_all_levels '
        'every_sufficiently_large_j uniform_positive_constants').split()),'material premises')
    need(data['scope']=='conditional_only' and data['regularity']=='OPEN' and data['reserved_D3']=='0'
         and data['numerical_premises'] is False and data['derivation']==sha(HERE/'HANDOVER_THEOREM.md')
         and data['fixed_shell_audit']['status']=='PASS','analytic scope')
    todo={(b,l,g,p) for b in range(2,6) for l in range(3) for g in range(4) for p in range(3)}
    proved=0
    for row in data['material']:
        b,l,g,p=[F(row[s]) for s in ('height','fraction_loss','multiplicity','power')]
        key=(2*b,2*l,2*g,p)
        need(key in todo,'duplicated price')
        todo.remove(key)
        surplus=2+2*g-2*l-2*b
        need(2*F(row['exponent'])==surplus,'material exponent')
        excluded=surplus>0 or (surplus==0 and p<=1)
        need(row['status']==('PASS' if excluded else 'OPEN'),'wrong series')
        proved+=int(excluded)
    need(not todo,'incomplete material search')
    return dict(conditional=proved,open=len(data['material'])-proved,scope='series only')


def verify(root):
    archive=read(W/'worst_replays_final.json.gz')
    manifest=json.loads((root/'manifest.json').read_text())
    need(manifest['base']==BASE and manifest['regularity']=='OPEN' and not manifest['proof'],'scope')
    for f,expected in manifest['files'].items():
        need(sha(root/f)==expected,'changed evidence '+f)
    for f,expected in manifest['sources'].items():
        need(sha(HERE.parents[3]/f)==expected,'changed source '+f)
    zones_check(root)
    evidence={}
    ref={}
    for name,size in CASES.items():
        data=rows(root/name/'nodes')
        booklet=json.loads((root/name/'run.json').read_text())
        spec=booklet['spec']
        need(len(data)==size and spec['nu']==.0001 and spec['input']==sha(W/'ic'/spec['ic']),'incomplete '+name)
        need([d['solve'] for d in data]==booklet['rows'],'run mismatch')
        need(abs(data[0]['solve']['E']-.5)<1e-10 and abs(data[0]['solve']['Z']-4.89255963064659)<1e-10,
             'equal energy and enstrophy')
        full=rows(root/name/'detail')
        need(len(full)>=2 and full[-1]['solve']==data[-1]['solve'],'missing detail')
        evidence[name]=dict(nodes=check_nodes(data),panel=max(check_full(d) for d in full),
                            fields=len(full),ratio=data[-1]['solve']['Z']/data[0]['solve']['Z'],
                            tail=data[-1]['solve']['tail'])
        if name.startswith('K5-'):
            x=metrics(data)
            common=data[::2] if name.endswith('half') else data
            x['common']=sum(d['marker']['P']<0<d['eigen'][0] for d in common[2:])
            need(x['common']==19,'marker/positive definite')
            ref[name]=x
        if name in ('K5-80','K5-112'):
            N=spec['N']
            evidence[name]['archive_error']=comparison(archive,data,N)
            evidence[name]['checkpoints']=[snapshot(root/name/'checkpoints'/f'{i:03}.npz',N,data[i])
                                           for i in (10,20)]
            for d in full:
                original=archive[f'fine/opt09_N{N}.json']['rows'][round(d['solve']['t']/.025)]
                if 'dp' in original:
                    need(abs(d['Pdot']-original['dp'])<1e-6 and
                         abs(sum(d['terms']['pressure'])-np.sum(original['dp_pressure']))<1e-6,'pressure')
        if 'split' in spec or name=='K5-112':
            evidence[name]['feedback']=pressure_record(root,name)
        if 'split' in spec or name=='K5-112':
            history=rows(root/name/'feedback')
            need(len(history)==size,'history missing')
            control=rows(root/name/'return') if name=='K5-112' else full
            need(len(control)>=2,'missing return')
            for d in control:
                check_full(d)
                i=round(d['solve']['t']/spec['sample'])
                need(peak(np.array(d['pressure']['history'])[...,0]-history[i]['matrix'])<1e-6,
                     'adjoint feedback')
    x=ref['K5-112']
    for k,target in [('directed',1.97288678),('extra',4.07280428),('ratio',4.00808218)]:
        need(round(float(x[k]),8)==target,k)
    return dict(scope='stored numerical balances and algebra only',reference='PASS',proof=False,
                regularity='OPEN',numerical='REFINE',cases=evidence,K5=ref,checks=rational(),prices=material_prices(root))


def literal(a):
    return a.tolist()


if __name__=='__main__':
    dst=Path(sys.argv[2])
    result=verify(Path(sys.argv[1]))
    dst.write_text(json.dumps(result,default=literal,allow_nan=False,indent=2)+'\n')
    print('PASS reference / REFINE transfer / GLOBAL REGULARITY OPEN')
