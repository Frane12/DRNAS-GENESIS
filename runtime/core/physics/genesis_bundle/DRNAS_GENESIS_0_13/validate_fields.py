"""Fresh parametrized transfer and adversarial controls after source freeze."""
import json,random,tempfile,copy,hashlib
from collections import Counter
from pathlib import Path
from field_engine import *
from benchmark_fields import fixtures

def read_result(c,r,expected):
    if r['status']!='DERIVED' or r.get('audit')!='VERIFIED':return False
    val=c.parse(expected);env=c.values.copy();c.values.update(c.symbols)
    try:return bool(equiv(c.parse(r['expression']),val))
    finally:c.values=env

def control_suite():
    c=FieldCatalog();cases={n:(p,e) for n,p,e,_ in fixtures(c)};p=cases['wave_E0'][0];cert=derive(c,p,10000,5);out=[]
    def record(name,fn,expected):
        try:got=fn()
        except (ValueError,TypeError,KeyError,IndexError,S.PolynomialError) as e:got='REJECTED'
        out.append({'name':name,'observed':got,'expected':expected,'pass':got==expected});print('control',name,got,got==expected,flush=True)
    record('valid certificate',lambda:audit(FieldCatalog(),p,cert),True)
    def forge(key,value):
        q=copy.deepcopy(cert);q[key]=value;return audit(FieldCatalog(),p,q)
    record('false expression',lambda:forge('expression','0'),False)
    record('false latex',lambda:forge('latex','0'),False)
    record('wrong catalog hash',lambda:forge('field_catalog_sha256','0'*64),False)
    record('wrong task hash',lambda:forge('task_sha256','0'*64),False)
    def badstep(op,change):
        q=copy.deepcopy(cert);st=next(s for s in q['steps'] if s['op']==op);st.update(change);return audit(FieldCatalog(),p,q)
    record('future parent',lambda:badstep('differentiate',{'parents':[999]}),False)
    record('forged derivative axis',lambda:badstep('differentiate',{'axis':'bad'}),False)
    record('forged source',lambda:badstep('law',{'id':'not_a_law'}),False)
    record('forged intermediate',lambda:badstep('differentiate',{'equation':'0'}),False)
    q=copy.deepcopy(p);q['assumptions'].remove('vacuum_source_free')
    record('missing physical assumptions',lambda:derive(FieldCatalog(),q,10000,5)['status'],'UNKNOWN')
    q=copy.deepcopy(p);q['exclude_laws']=['em.gaussE']
    record('missing electric Gauss constraint',lambda:derive(FieldCatalog(),q,1500,2)['status'],'UNKNOWN')
    record('budget exhaustion',lambda:derive(FieldCatalog(),p,1,5)['status'],'UNKNOWN')
    record('dimension mismatch',lambda:str(c.parse('q+vel')),'REJECTED')
    record('unsupported tensor contraction',lambda:str(c.parse('dot(E,sigma)')),'REJECTED')
    record('division by unproved nonzero field',lambda:str(c.parse('q/q')),'REJECTED')
    record('nonsmooth square root derivative',lambda:str(c.parse('d(sqrt(q**2),t)')),'REJECTED')
    record('unknown symbol',lambda:str(c.parse('unknown_quantity')),'REJECTED')
    record('unsafe expression syntax',lambda:str(c.parse('__import__("os")')),'REJECTED')
    record('mixed partial derivatives commute',lambda:bool(equiv(c.parse('d(d(E[0],t),x)'),c.parse('d(d(E[0],x),t)'))),True)
    record('declared constant derivative',lambda:str(c.parse('d(c,t)')),'0')
    record('declared independent coordinate',lambda:str(c.parse('d(q,x)')),'0')
    return out

def transfer():
    rng=random.Random(2026112705);out=[];zero=[0]*7;speed=[0,1,-1,0,0,0,0];freq=[0,0,-1,0,0,0,0];diff=[0,2,-1,0,0,0,0]
    with tempfile.TemporaryDirectory() as td:
        path=Path(td)/'generated.json'
        for i in range(30):
            # New field/parameter names and coefficients, known structural
            # families. The implementation is not modified after generation.
            tag=f'n{i}_{rng.randrange(10**6)}';a='a'+tag;b='b'+tag;u='u'+tag;v='v'+tag;h='h'+tag;axis=rng.choice(['x','y','z']);m,n=rng.sample([2,3,5,7,11,13],2);sgn=rng.choice([-1,1]);domain='synthetic';conditions=['smooth','declared_synthetic_axioms'];params={};fields={};laws=[]
            def param(k,d):params[k]={'dimension':d,'positive':True}
            def field(k,d,dep):fields[k]={'dimension':d,'depends':dep,'shape':[],'positive':False}
            def law(l,r):laws.append(dict(id=f'law{len(laws)}',domain=domain,lhs=l,rhs=r,conditions=conditions))
            if i<10:
                family='coupled_wave';param(a,speed);param(b,speed);field(u,zero,[axis,'t']);field(v,zero,[axis,'t']);law(f'd({u},t)',f'{m}*{a}*d({v},{axis})');law(f'd({v},t)',f'{sgn*n}*{b}*d({u},{axis})');target=f'd(d({u},t),t)';known=[a,b,f'd(d({u},{axis}),{axis})'];expected=f'{sgn*m*n}*{a}*{b}*d(d({u},{axis}),{axis})';axes=[axis,'t']
            elif i<20:
                family='quadratic_invariant';param(a,freq);param(b,freq);field(u,zero,['t']);field(v,zero,['t']);field(h,freq,['t']);law(f'd({u},t)',f'{m}*{a}*{v}');law(f'd({v},t)',f'-{n}*{b}*{u}');law(h,f'({n}*{b}*{u}**2+{m}*{a}*{v}**2)/2');target=f'd({h},t)';known=[];expected='0';axes=['t']
            else:
                family='nonlinear_transport';param(a,diff);field(u,zero,[axis,'t']);field(v,[0,1,-1,0,0,0,0],[axis,'t']);law(v,f'-{m}*{a}*{u}*d({u},{axis})');law(f'd({u},t)',f'-d({v},{axis})');target=f'd({u},t)';known=[a,u,f'd({u},{axis})',f'd(d({u},{axis}),{axis})'];expected=f'{m}*{a}*(d({u},{axis})**2+{u}*d(d({u},{axis}),{axis}))';axes=[axis]
            cat=dict(version=1,parameters=params,fields=fields,laws=laws);path.write_text(json.dumps(cat));c=FieldCatalog(path)
            p=dict(domains=[domain],assumptions=conditions,target=target,known=known,axes=axes,prolongation=1);r=derive(c,p,15000,5);ok=read_result(c,r,expected)
            out.append(dict(id=i,family=family,task=p,catalog=cat,expected=expected,result=r,correct=ok));print('transfer',i,family,r['status'],ok,r['work'],flush=True)
    return out
if __name__=='__main__':
    hashes={n:hashlib.sha256((ROOT/n).read_bytes()).hexdigest() for n in ['field_engine.py','field_catalog.json','catalog_engine.py','catalog.json','validate_fields.py']}
    controls=control_suite();rows=transfer();out=dict(source_hashes=hashes,seed=2026112705,controls=controls,transfer=rows,summary=dict(controls_total=len(controls),controls_pass=sum(r['pass'] for r in controls),transfer_total=len(rows),transfer_correct=sum(r['correct'] for r in rows),statuses=dict(Counter(r['result']['status'] for r in rows))));(ROOT/'validation_0_5.json').write_text(json.dumps(out,indent=2)+'\n');print(out['summary'])
