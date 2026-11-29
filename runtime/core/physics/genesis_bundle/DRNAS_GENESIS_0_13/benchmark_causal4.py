import json,random,copy,hashlib,subprocess,sys
from fractions import Fraction as Q
from pathlib import Path
from causal4 import solve
from causal4_verify import audit
import sympy as s

def run():
    rng=random.Random(19031);rows=[]
    for i in range(24):
        x=[rng.randint(-8,8) for _ in range(3)];r=rng.randint(1,4);axis=i%3;y=x.copy();y[axis]+=r
        start=-20-rng.randint(0,8);end=start+4;mid=(start+end)//2
        ps=[{'channel':'R','position':x,'interval':[start,end],'amplitude':rng.choice([-3,-1,1,2,4]),'shape':rng.choice(['box','smooth'])},{'channel':'W','position':x,'interval':[start-2,end-2],'amplitude':rng.choice([-2,1,3]),'shape':'smooth'}]
        es=[{'id':k,'position':y,'time':t+r} for k,t in [('before',start-3),('during',mid),('after',end+2)]]
        for b in ['flat','ds_minimal','ds_conformal']:
            H=0 if b=='flat' else str(Q(i%4+1,4));t={'kind':'retarded_4d','background':b,'H':H,'pulses':ps,'events':es};c=solve(t);assert audit(t,c)
            bad=copy.deepcopy(c);bad['rows'][2]['channels']['R']['tail']='999';assert not audit(t,bad)
            for j in range(3):
                for p in c['rows'][j]['parts']:
                    g=Q(p['ray_frequency_ratio']);vt=Q(p['transported_u_t']);vp=Q(p['transported_u_parallel']);assert vt*vt-vp*vp==1 and g*(vt-vp)==1
            assert all(Q(v['total'])==0 for v in c['rows'][0]['channels'].values())
            assert all(Q(v['direct'])==0 for v in c['rows'][2]['channels'].values())
            assert Q(c['rows'][2]['channels']['R']['tail'])==(Q(H)**2*4*ps[0]['amplitude'] if b=='ds_minimal' else 0)
            # Simultaneous translation and proper cyclic rotation of the spatial axes.
            t2=copy.deepcopy(t)
            for ob in t2['pulses']+t2['events']:
                a=ob['position'];ob['position']=[a[1]+3,a[2]-2,a[0]+7]
            c2=solve(t2);assert audit(t2,c2)
            assert [r['channels'] for r in c2['rows']]==[r['channels'] for r in c['rows']]
            for r1,r2 in zip(c['rows'],c2['rows']):
                for p1,p2 in zip(r1['parts'],r2['parts']):
                    assert p2['ray_direction']==p1['ray_direction'][1:]+p1['ray_direction'][:1]
            rows.append({'task':t,'certificate':c,'transformed_task':t2,'transformed_certificate':c2,'tamper_rejected':True})
    # Polynomial-independent checks in source-free regions (away from front endpoints).
    t,r=s.symbols('eta r',real=True,nonzero=True);p=s.Function('p');P=s.Function('P');u=t-r
    direct=t*u*p(u)/r;tail=P(u)
    def L(v,ds=True,conformal=False):return s.diff(v,t,2)-(2/t*s.diff(v,t) if ds else 0)-s.diff(v,r,2)-2/r*s.diff(v,r)+(2*v/t**2 if conformal else 0)
    residuals=[s.simplify(L(p(u)/r,False)),s.simplify(L(direct,True,True)),s.simplify(L(direct+tail).subs(s.Subs(s.Derivative(P(s.Symbol('_xi_1')),s.Symbol('_xi_1')),s.Symbol('_xi_1'),u),p(u)))]
    # Sympy represents derivatives at eta-r by Subs with generated dummy symbols; replace via chain rule directly.
    residuals[2]=s.simplify(L(direct+tail).replace(lambda x:isinstance(x,s.Subs) and isinstance(x.expr,s.Derivative) and x.expr.expr.func==P,lambda x:p(x.point[0]) if len(x.expr.variables)==1 else s.diff(p(x.expr.variables[0]),x.expr.variables[0],len(x.expr.variables)-1).subs(x.expr.variables[0],x.point[0])))
    assert residuals==[0,0,0],residuals
    # de Sitter tetrad transport along null ray: eta_e fixed, g=eta/eta_e.
    e=s.symbols('eta_e',nonzero=True);g=t/e;vt=(g+1/g)/2;vp=(g-1/g)/2
    assert s.simplify(s.diff(vt,t)-vp/t)==0 and s.simplify(s.diff(vp,t)-vt/t)==0
    example=json.loads(Path('example_causal4.json').read_text());bad_inputs=[]
    for mutate in ['coincident','irrational','positive_time','budget']:
        x=copy.deepcopy(example);b=2000
        if mutate=='coincident':x['events'][0]['position']=[0,0,0]
        if mutate=='irrational':x['events'][0]['position']=[1,1,0]
        if mutate=='positive_time':x['events'][0]['time']=1
        if mutate=='budget':b=1
        try:solve(x,b)
        except ValueError:bad_inputs.append(mutate)
        else:raise AssertionError(mutate)
    result={'seed':19031,'tasks':len(rows),'transformed_tasks':len(rows),'tampered_rejected':len(rows),'negative_inputs':bad_inputs,'symbolic_pde_residuals':list(map(str,residuals)),'transport_symbolic_residuals':['0','0'],'cases':rows}
    Path('causal4_results.json').write_text(json.dumps(result,indent=2));print(json.dumps({k:v for k,v in result.items() if k!='cases'},indent=2))
if __name__=='__main__':run()
