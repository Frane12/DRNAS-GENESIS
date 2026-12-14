"""HOLDOUT34: targeted, frozen support expansion of two failed HOLDOUT33 cases.
Full rational untruncated T3 PDE residual, same inputs, window and threshold.
No new independent holdout; no R3 or global claim. Negative outcomes retained.
"""
from pathlib import Path
import sys,json,hashlib,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'RAW-HOLDOUT-SEGMENT33'))
import check33 as h
import check31 as d31
from check33 import F,up,rt,q2,advance
def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':')).encode()
def sha(x):return hashlib.sha256(x).hexdigest()

def l2_cells(data,mode_bounds,K,nu):
    # A norm and square-energy comparator on the same error trajectory.
    a=F(0);out=[]
    for z,fa in zip(data,mode_bounds):
        dt,g=z['dt'],z['g'];end,local=advance(a,(g-nu)*dt,z['r0']*dt)
        candidates=[(end,local)]
        for cutoff in (0,K*K,4*K*K):
            low=rt(sum(x*x for q,x in fa.items() if q2(q)<=cutoff))
            high=rt(sum(x*x/q2(q) for q,x in fa.items() if q2(q)>cutoff))
            for mu in (nu/4,nu/2,3*nu/4,nu):
                y,l=advance(a*a,2*(g-nu+mu)*dt,(2*low*local+high*high/(2*mu))*dt)
                candidates.append((rt(y),rt(l)))
        a=min(x[0] for x in candidates);ac=min(x[1] for x in candidates)
        out.append(dict(z,A=min(ac,z['A'])))
    return out

def mixed_candidate(B,R,z,nu,allow_split):
    # Split the linear work (e.grad)v between differentiated strain/Hessian
    # and direct L2 times Delta-error. Retain the original branches.
    dt,g,H,A=z['dt'],z['g'],z['H'],z['A'];allbounds=[]
    for shift,rem,N in d31.branches(R,nu,allow_split):
        theta=(2*g+shift)*dt
        if theta>4:continue
        end,local=advance(B,theta,(H*A+z['r1'])*dt)
        allbounds.append((end,local,N,'norm'));cap=min(R,local)
        for low,high in z['splits']:
            for mu in (rem/2,rem):
                for t in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
                    theta2=((4-2*t)*g+2*shift+mu)*dt
                    if theta2>4:continue
                    src=2*((1-t)*H*A+low)*cap+(2*t*g*A+high)**2/mu
                    y,loc=advance(B*B,theta2,src*dt)
                    allbounds.append((rt(y),rt(loc),N,'mixed' if t else 'square'))
    if not allbounds:return None
    local=min(x[1] for x in allbounds)
    if local>=R:return None
    end,_,N,route=min(allbounds,key=lambda x:x[0])
    return end,local,N,route

def validate_trace(r,M):
    last=F(0)
    for j,c in enumerate(r['trace']):
        assert c['j']==j and F(c['incoming'])==last
        assert F(c['incoming'])<F(c['cap']) and F(c['local'])<F(c['cap'])
        assert F(c['end'])<=F(c['local'])
        last=F(c['end'])
    assert len(r['trace'])==(M if r['certified'] else r['completed_cells'])
    if r['certified']:
        assert all(not p or F(x)<h.threshold for p,x in zip(r['passed'],r['S']))

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--case',choices=['H02','H03'],required=True);args=ap.parse_args()
    frozen=json.loads((HERE/'support.json').read_text())
    assert sha(canonical(frozen))=='eefcb0b9b613e12f0df066033692b048a873eb71f8880e3c94fc1555c7fea2e3'
    entry=frozen[args.case];case=entry['case'];M=entry['M'];K=case['K'];nu=F(case['nu'])
    protocol=json.loads((HERE.parent/'RAW-HOLDOUT-SEGMENT33'/'protocol.json').read_text())
    assert case==next(x for x in protocol['cases'] if x['id']==args.case)
    assert h.threshold==F(29,250) and M==128 and int(protocol['rounding_scale'])==h.Q
    field=h.initial_general(case)
    init=[dict(q=list(q),coefficient=list(v)) for q,v in sorted(field.items())]
    assert sha(canonical(init))==entry['initial_field_sha256']
    old=h.donors(field,K);assert old==entry['original_B0']
    positive={tuple(q) for q in entry['positive_modes']}
    assert len(positive)=={'H02':64,'H03':101}[args.case]
    assert all(q>h.neg(q) for q in positive)
    support=positive|{h.neg(q) for q in positive};assert set(field)<=support
    h.lattice_certificate();h.controls(case)
    mode_bounds=[];original=h.resbox
    def capture(*a,**kw):
        fa=original(*a,**kw);mode_bounds.append(fa);return fa
    h.resbox=capture
    try:data,act,pos,omitted,nm=h.make_cells(case,field,M,support)
    finally:h.resbox=original
    assert len(mode_bounds)==len(data)==M
    Av=[up(act[i]/F(old[i]['B0'])) for i in range(2)]
    def total(kind):
        return up(sum(z['dt']*rt(sum(q2(q)*x*x for q,x in fa.items()
                   if kind=='all' or (q in support)==(kind=='retained'))) for z,fa in zip(data,mode_bounds)))
    diag=dict(M=M,reference_modes=len(support),full_residual_modes=nm,
      I0=str(up(sum(z['dt']*z['r0'] for z in data))),I1=str(total('all')),
      I1_retained=str(total('retained')),I1_omitted=str(total('omitted')),
      Av=list(map(str,Av)),positive_cells=pos)
    print('full_residual',args.case,diag,flush=True)
    prm=(args.case,F(0),F(0),K,nu)
    baseline=d31.dynamic(prm,data,old,Av,True)
    improve_l2=l2_cells(data,mode_bounds,K,nu)
    assert all(z['A']<=w['A'] for z,w in zip(improve_l2,data))
    saved=d31.cell_candidate
    try:
        d31.cell_candidate=mixed_candidate
        mixed=d31.dynamic(prm,data,old,Av,True)
        combined=d31.dynamic(prm,improve_l2,old,Av,True)
    finally:d31.cell_candidate=saved
    routes={'baseline_enriched':baseline,'mixed':mixed,'combined':combined}
    for r in routes.values():validate_trace(r,M)
    row=dict(case=case,boot=any(r['certified'] for r in routes.values()),
      passed=[any(r['certified'] and r['passed'][i] for r in routes.values()) for i in range(2)])
    result=dict(scope='Targeted regression, T3 finite window, original HOLDOUT33 is unchanged; R3 OPEN',
       source_artifact_sha256='cc3cd93b59662e3b62e77f309d9f6ee109837648543e11774fefb6f70c65a9a1',
       frozen_support_sha256=sha(canonical(frozen)),row=row,diagnostics=diag,routes=routes)
    p=HERE/f'result_{args.case}.json';p.write_text(json.dumps(result,indent=2)+'\n')
    print('result',row,{k:{a:b for a,b in v.items() if a!='trace'} for k,v in routes.items()},flush=True)
    print('sha256',sha(p.read_bytes()),flush=True)
if __name__=='__main__':main()
