"""SEGMENT32: last G2 case; symmetric strain instead of full gradient,
matched time/space refinement and full-PDE residual on normalized T^3.
SEGMENT31 inherited ledger is hash checked. R^3 OPEN.
"""
from pathlib import Path
import sys,json,hashlib
HERE=Path(__file__).resolve().parent
P=HERE.parent
sys.path.insert(0,str(P/'RAW-DYNAMIC-SPLIT31'))
from check31 import F,up,dynamic,donor,key,lattice_certificate
from check30 import make_cells,references,neg
from check28 import advance,run_radius,C

def strain_data(data,nu):
    # For solenoidal reference v, both gradient-energy bilinear
    # forms involving a single derivative of v contract against
    # symmetric tensors. L2 uses the same symmetric strain S(v).
    # In each imaginary-real Fourier mode i*w_q, q dot w_q=0:
    # ||sym(q tensor w_q)||_op=|q|*|w_q|/2.
    # Thus half of SEGMENT30's outward sum g is a valid strain bound.
    # The Hessian bound H and full residual are unchanged.
    out=[];a=F(0)
    for x in data:
        z=dict(x);z['g']=x['g']/2
        a,A=advance(a,(z['g']-nu)*z['dt'],z['r0']*z['dt'])
        z['A']=A;out.append(z)
    return out

def report(t):
    return {k:v for k,v in t.items() if k!='trace'}

def compare(prm,data,old,Av):
    nu=prm[-1]
    newdata=strain_data(data,nu)
    routes={}
    for label,z in [('full-gradient',data),('strain',newdata)]:
        static=[]
        for ratio in (F(1,2),F(2,3),F(3,4),F(7,8),F(15,16),F(31,32)):
            tr=run_radius(prm,z,ratio*nu/C,old,Av)
            static.append(tr)
        pure=dynamic(prm,z,old,Av,False)
        split=dynamic(prm,z,old,Av,True)
        routes[label]=dict(static=static,moving_pure=pure,moving_split=split)
    return routes

def candidates(routes):
    out=[]
    for label,r in routes.items():
        out.extend((label,'static',t) for t in r['static'] if t['certified'])
        out.extend((label,k,r[k]) for k in ('moving_pure','moving_split') if r[k]['certified'])
    return out

def enrich(support,omitted,n):
    pairs=sorted((q for q in omitted if q>neg(q) and omitted[q]>0 and q not in support),
                 key=lambda q:(-omitted[q],q))[:n]
    return set(support)|{q for p in pairs for q in (p,neg(p))}

def controls():
    # Matrix identity for a divergence-free Fourier mode:
    # (q w^T + w q^T)^2 = |w|^2 q q^T + |q|^2 w w^T.
    # The matrix vanishes on the orthogonal complement of span(q,w)
    # and has eigenvalues +/-|q| |w|. Division by two gives strain.
    for q,w in [((2,1,0),(1,-2,3)),((4,4,0),(1,-1,0)),((0,1,1),(1,1,-1))]:
        assert sum(a*b for a,b in zip(q,w))==0
        A=[[q[i]*w[j]+w[i]*q[j] for j in range(3)] for i in range(3)]
        for i in range(3):
            for j in range(3):
                assert sum(A[i][k]*A[k][j] for k in range(3))==sum(x*x for x in w)*q[i]*q[j]+sum(x*x for x in q)*w[i]*w[j]
    # The scalar bound must be recomputed, not reused with the smaller g.
    z=dict(dt=F(1,10),g=F(1,2),r0=F(1,100))
    a=strain_data([z],F(1,50))[0]
    assert a['g']==F(1,4) and a['A']>0
    print('Symmetric strain algebra controls passed.',flush=True)

def main():
    controls();lat=lattice_certificate()
    p=P/'RAW-DYNAMIC-SPLIT31'/'results31.json'
    assert hashlib.sha256(p.read_bytes()).hexdigest()=='7fece3e1edcf9300e815d6001f5a16abd816a7605ea7dd53dc8fb0937dca25fc'
    base=json.loads(p.read_text())['rows']
    assert len(base)==48 and sum(r['boot'] for r in base)==47
    assert [sum(r['passed'][i] for r in base) for i in range(2)]==[47,47]
    remaining=[r for r in base if not(r['boot'] and all(r['passed']))]
    assert len(remaining)==1
    prm=key(remaining[0]);assert prm==(2,F(1,10),F(1,20),4,F(1,50))
    old=donor(prm);support0={q for _,q in references(prm)[1]}
    assert len(support0)==70
    ledger=[];certs=[]
    def stage(tag,M,support):
        data,act,pos,omitted,nm=make_cells(prm,M,support)
        Av=[up(act[i]/F(old[i]['B0'])) for i in range(2)]
        dg=dict(tag=tag,M=M,reference_modes=len(support),full_residual_modes=nm,
                positive_cells=pos,Av=list(map(str,Av)),
                I0=str(up(sum(z['dt']*z['r0'] for z in data))),
                I1=str(up(sum(z['dt']*z['r1'] for z in data))),
                integrated_gradient=str(up(sum(z['dt']*z['g'] for z in data))),
                integrated_strain=str(up(sum(z['dt']*z['g']/2 for z in data))))
        print('reference',dg,flush=True)
        routes=compare(prm,data,old,Av)
        for label,r in routes.items():
            print('comparison',tag,label,dict(static_boot=any(t['certified'] for t in r['static']),
                  static_pass=[any(t['certified'] and t['passed'][i] for t in r['static']) for i in range(2)],
                  pure=report(r['moving_pure']),split=report(r['moving_split'])),flush=True)
        cc=candidates(routes)
        certs.extend((tag,label,route,t) for label,route,t in cc)
        ledger.append(dict(reference=dg,routes=routes))
        return omitted
    def closed():
        return any(all(t['passed']) for _,_,_,t in certs)
    # First reproduce original 64-cell reference and rank omitted modes.
    om0=stage('baseline-64',64,support0)
    support1=enrich(support0,om0,16)
    assert len(support1)==102
    # Reproduce SEGMENT31's same spatial/time setting. Do not mix the
    # reference improvement with a change in the error comparison.
    om1=stage('baseline-refined-128',128,support1)
    if not closed():
        # Matched space-only refinement at the same time resolution.
        support2=enrich(support1,om1,32)
        om2=stage('space-only-128',128,support2)
        # Matched time-only refinement on the identical 102-mode support.
        if not closed():stage('time-only-256',256,support1)
        if not closed():
            om3=stage('combined-256',256,support2)
            if not closed():
                support3=enrich(support2,om3,32)
                stage('combined-extra-256',256,support3)
    r=dict(remaining[0]);r['segment32_boot']=bool(certs)
    if certs:
        r['boot']=True
        r['passed']=[r['passed'][i] or any(t['passed'][i] for _,_,_,t in certs) for i in range(2)]
        r['segment32_best_E1']=str(min(F(t['E1']) for _,_,_,t in certs))
        r['segment32_best_S']=[str(min(F(t['S'][i]) for _,_,_,t in certs)) for i in range(2)]
        r['segment32_successes']=[dict(stage=s,bound=b,route=k,E1=t['E1'],S=t['S'],passed=t['passed'])
                                  for s,b,k,t in certs]
    rows=[r if key(x)==prm else x for x in base]
    assert all(not a['boot'] or b['boot'] for a,b in zip(base,rows))
    assert all(not a['passed'][i] or b['passed'][i] for a,b in zip(base,rows) for i in range(2))
    stats=dict(parameters=48,targeted=1,old_boot=47,boot=sum(x['boot'] for x in rows),
               old_pass=[47,47],passed=[sum(x['passed'][i] for x in rows) for i in range(2)],
               references=len(ledger),full_gradient_boot=any(b=='full-gradient' for _,b,_,_ in certs),
               strain_boot=any(b=='strain' for _,b,_,_ in certs),
               full_gradient_pass=[any(b=='full-gradient' and t['passed'][i] for _,b,_,t in certs) for i in range(2)],
               strain_pass=[any(b=='strain' and t['passed'][i] for _,b,_,t in certs) for i in range(2)])
    print('target',r,flush=True);print('summary',stats,flush=True)
    obj=dict(scope='T3 finite windows, R3 OPEN',lattice=lat,stats=stats,rows=rows,ledger=ledger)
    p=HERE/'results32.json';p.write_text(json.dumps(obj,indent=2)+'\n')
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
