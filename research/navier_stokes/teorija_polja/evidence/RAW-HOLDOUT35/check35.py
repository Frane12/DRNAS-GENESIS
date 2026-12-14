"""HOLDOUT35 targeted regression. Original frozen inputs/threshold, full T3 residual.
H07 fixed support; H05 bounded deterministic omitted-mode enrichment.
No new independent holdout; no universal or R3 claim.
"""
from pathlib import Path
import sys,json,hashlib,argparse
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'RAW-HOLDOUT34'))
import check34 as prior
h=prior.h; d31=prior.d31
F=prior.F; up=prior.up; rt=prior.rt; q2=prior.q2
def canon(x):return json.dumps(x,sort_keys=True,separators=(',',':')).encode()
def sha(x):return hashlib.sha256(x).hexdigest()
def save(p,obj):
    tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(obj,indent=2)+'\n')
    tmp.replace(p)

def evaluate(case,field,M,support,old):
    K=case['K'];nu=F(case['nu'])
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
    print('full_residual',case['id'],diag,flush=True)
    prm=(case['id'],F(0),F(0),K,nu)
    baseline=d31.dynamic(prm,data,old,Av,True)
    improve_l2=prior.l2_cells(data,mode_bounds,K,nu)
    assert all(z['A']<=w['A'] for z,w in zip(improve_l2,data))
    saved=d31.cell_candidate
    try:
        d31.cell_candidate=prior.mixed_candidate
        combined=d31.dynamic(prm,improve_l2,old,Av,True)
    finally:d31.cell_candidate=saved
    routes={'baseline_enriched':baseline,'combined':combined}
    for r in routes.values():prior.validate_trace(r,M)
    passed=[any(r['certified'] and r['passed'][i] for r in routes.values()) for i in range(2)]
    boot=any(r['certified'] for r in routes.values())
    stage=dict(diagnostics=diag,positive_modes=[list(q) for q in sorted(support) if q>h.neg(q)],
      support_sha256=sha(canon([list(q) for q in sorted(support)])),routes=routes,boot=boot,passed=passed)
    print('stage_result',case['id'],dict(M=M,modes=len(support),boot=boot,passed=passed),
          {k:{a:b for a,b in v.items() if a!='trace'} for k,v in routes.items()},flush=True)
    return stage,omitted

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--case',choices=['H05','H07'],required=True);args=ap.parse_args()
    frozen=json.loads((HERE/'support.json').read_text())
    assert sha(canon(frozen))=='50dbd7b05ab7ea523d109d0c44d3493812d37c887e996b9400d02b130ea98ec8'
    entry=frozen[args.case];case=entry['case'];M=entry['M'];K=case['K'];nu=F(case['nu'])
    protocol=json.loads((HERE.parent/'RAW-HOLDOUT-SEGMENT33'/'protocol.json').read_text())
    assert case==next(x for x in protocol['cases'] if x['id']==args.case)
    assert h.threshold==F(29,250) and M==128 and int(protocol['rounding_scale'])==h.Q
    field=h.initial_general(case)
    init=[dict(q=list(q),coefficient=list(v)) for q,v in sorted(field.items())]
    assert sha(canon(init))==entry['initial_field_sha256']
    old=h.donors(field,K);assert old==entry['original_B0']
    positive={tuple(q) for q in entry['positive_modes']}
    assert len(positive)=={'H05':128,'H07':89}[args.case]
    assert all(q>h.neg(q) for q in positive)
    support=positive|{h.neg(q) for q in positive};assert set(field)<=support
    h.lattice_certificate();h.controls(case)
    budget=3 if args.case=='H05' else 1
    result=dict(scope='Targeted regression, T3 finite window, original HOLDOUT33 unchanged; R3 OPEN',
       source_artifact_sha256='cc3cd93b59662e3b62e77f309d9f6ee109837648543e11774fefb6f70c65a9a1',
       frozen_support_sha256=sha(canon(frozen)),case=case,initial_field_sha256=sha(canon(init)),
       threshold=str(h.threshold),budget=budget,stages=[],status='running')
    out=HERE/f'result_{args.case}.json';save(out,result)
    for i in range(budget):
        try:stage,omitted=evaluate(case,field,M,support,old)
        except h.ResourceGuard as exc:
            result['stages'].append(dict(M=M,reference_modes=len(support),resource_guard=str(exc)))
            result['status']='resource_guard';break
        result['stages'].append(stage);save(out,result)
        if all(stage['passed']):
            result['status']='both_pass';break
        if i+1==budget:
            result['status']='budget_exhausted';break
        new=h.enrich(support,omitted,64)
        if len(new)==len(support):
            result['status']='no_new_modes';break
        assert support<=new and len(new)<=512
        support=new
    complete=[s for s in result['stages'] if 'passed' in s]
    result['row']=dict(case=case,boot=any(s['boot'] for s in complete),
       passed=[any(s['passed'][i] for s in complete) for i in range(2)])
    save(out,result)
    print('final_result',result['row'],result['status'],flush=True)
    print('sha256',sha(out.read_bytes()),flush=True)
if __name__=='__main__':main()
