"""Reproduce the additional spatial and temporal diagnostic arms on T3."""
from focus import Path,json,BASE,PARENT,prev,F,up,strain,check_trace,CG,controls,argparse

def evaluate(case,field,support,data,act,pos,nm):
    nu=F(case['nu'])
    old=prev.donors(field,case['K'])
    Av=[up(act[i]/F(old[i]['B0'])) for i in range(2)]
    result=strain(case,data,old,Av)
    check_trace(result,data,nu,CG)
    metrics={key:str(up(sum(x[key]*x['dt'] for x in data))) for key in ('r0','r1','g','H')}
    metrics['HA']=str(up(sum(x['H']*x['A']*x['dt'] for x in data)))
    return dict(case=case['id'],modes=len(support),cells=len(data),max_outputs=nm,metrics=metrics,
                first_r1=str(data[0]['r1']),Av=list(map(str,Av)),positive=pos,support=sorted(support),
                result=result)

def store(label,case,field,support,data,act,pos,nm):
    detail=evaluate(case,field,support,data,act,pos,nm)
    (BASE/(case['id']+'_'+label+'.json')).write_text(json.dumps(detail,indent=2)+'\n')
    print(case['id'],label,len(support),float(F(detail['metrics']['r1'])),detail['result']['completed_cells'],detail['result'].get('passed'),flush=True)

def main(code):
    controls()
    case=json.loads((PARENT/'protocol.json').read_text())['cases'][int(code[1:])-1]
    assert case['id']==code
    field=prev.initial_general(case)
    s0=prev.first_support(field,16)
    rank=prev.make_cells(case,field,64,s0)[3]
    s=prev.enrich(s0,rank,16)
    data,act,pos,om,nm=prev.make_cells(case,field,128,s)
    store('base',case,field,s,data,act,pos,nm)
    if code in ('H02','H03','H12'):
        tests=[('time',256,s),('space',128,prev.enrich(s,om,32))]
    else:
        tests=[('extra',128,prev.enrich(s0,rank,48))]
    for tag,M,t in tests:
        data,act,pos,om,nm=prev.make_cells(case,field,M,t)
        store(tag,case,field,t,data,act,pos,nm)
        if code=='H07' and tag=='extra':
            enhanced=prev.enrich(t,om,24)
            data,act,pos,_,nm=prev.make_cells(case,field,M,enhanced)
            store('expanded',case,field,enhanced,data,act,pos,nm)

if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('--case',choices=['H02','H03','H05','H07','H12'],required=True)
    main(p.parse_args().case)
