"""Independent stdlib/Fraction audit; no import of synthesizer, SymPy or NumPy."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
import json,hashlib,sys,random,copy
from audit_repair import variable,block,quadratic,diagshift,pd,psd2,null_vectors,dot,lorentz
ROOT=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def evaluate(c,s,d=0):
    return sum(v*s**(i-d)*prod(i-j for j in range(d)) for i,v in enumerate(c) if i>=d)
def prod(xs):
    r=1
    for x in xs:r*=x
    return r

def derive(B,r,p,theta):
    # Independently expand envelope using binomial coefficients.
    C=Q(p*(p+1),2);E=[(C*B*B+r*r)/4,-Q(p+1)*r/2,((p+1)**2-C)/4]
    h=[Q(comb(p-2,i))*(-r)**(p-2-i) for i in range(p-1)];g=[Q(0)]*(p+1)
    for i,v in enumerate(h):
        for j,w in enumerate(E):g[i+j]+=v*w
    U=evaluate(g,-B);g=[theta*x for x in g];g[0]+=(1-theta)*U
    c=[Q(0),Q(0)]+[2*x/Q((i+1)*(i+2)) for i,x in enumerate(g)]
    while len(c)>3 and c[-1]==0:c.pop()
    return c

def loss(B,r,p,mix,c,n):
    C=Q(p*(p+1),2)
    def E(s):return (C*B*B+(p+1)**2*s*s-C*s*s-2*(p+1)*r*s+r*r)/4
    pts=sorted({B*Q(2*i-n,n) for i in range(n+1)}|{r});rows=[]
    for L,R in zip(pts,pts[1:]):
        P=(B-L)/2;T=(B+R)/2;w=max(r-L,R-r);d=max(P**2/4,P*T)
        ff=2*(mix*w**(p-2)*max(E(L),E(R))+(1-mix)*(B+r)**(p-2)*E(-B));v1=p*w**(p-1);v2=p*(p-1)*w**(p-2)
        t=-2*evaluate(c,L,1)+2*d*v1
        rows.extend([(t+4*P*ff+(P+2*T)*w**p+4*P*(P+2*T)*v1+4*T*P**2*v2,[str(L),str(R),'space']),(t+8*P*T*v1+T*P**2*v2,[str(L),str(R),'time'])])
    return max(rows,key=lambda row:row[0])

def exact_hessian(bg,c,a,r,p):
    j=[variable(Q(v),i) for i,v in enumerate(bg)];u,v=j[:4],j[4:];sg=[1,-1,-1,-1];X=sum(s*x*x for s,x in zip(sg,u));Y=sum(s*x*x for s,x in zip(sg,v));Z=sum(s*x*y for s,x,y in zip(sg,u,v));S=X+Y;D=X*Y-Z**2
    L=S*Q(1,2)+sum(v*S**i for i,v in enumerate(c) if v)-a*D*(S-r)**p
    return [[L.h(i,k) for k in range(8)] for i in range(8)]

def verify(t,res,taskhash,deep=True):
    assert res['task_sha256']==taskhash and res['source_sha256']==sha(ROOT/'extend_action.py') and res['reference_sha256']==sha(ROOT/'results_0_9.json');assert res['complete'] and res['status']=='BOUNDED_INTERVAL_CERTIFICATE'
    ref=json.loads((ROOT/'results_0_9.json').read_text())['selected'];r=Q(ref['root']);margin=Q(t['margin']);M=t['mix_denominator'];count=0
    assert set(res['domains'])=={str(Q(x)) for x in t['domains']};key=lambda m:(Q(m['dip_c2']),Q(m['energy_lower']),-m['power'],-Q(m['mix']))
    for b,domain in res['domains'].items():
        B=Q(b);rows=domain['candidates'];assert len(rows)==len(t['powers'])*(M+1);seen=set()
        for m in rows:
            p=m['power'];theta=Q(m['mix']);assert p in t['powers'] and theta in {Q(j,M) for j in range(M+1)} and (p,theta) not in seen;seen.add((p,theta));count+=1
            c=derive(B,r,p,theta);H,w=loss(B,r,p,theta,c,t['intervals']);a=min((1-margin)/H,Q(t['scale_cap']));co=[a*x for x in c];s=r/3;dip=a*s*(s-r)**p/(Q(1,2)+evaluate(co,s,1));fp=Q(1,2)+evaluate(co,r,1);fpp=evaluate(co,r,2)
            assert Q(m['B'])==B and Q(m['root'])==r and Q(m['a'])==a and list(map(Q,m['coefficients']))==co and Q(m['loss_per_a'])==H and m['worst_interval']==w and Q(m['energy_lower'])==1-a*H>=margin and Q(m['dip_c2'])==dip and Q(m['parallel_c2_reentry'])==fp/(fp+2*r*fpp)
        assert domain['selected']==max(rows,key=key) and Q(domain['dip_ratio_vs_0_9'])==Q(domain['selected']['dip_c2'])/Q(ref['dip_c2_at_r_over_3'])
        assert set(domain['best_by_power'])==set(map(str,t['powers']))
        for p in t['powers']:assert domain['best_by_power'][str(p)]==max((x for x in rows if x['power']==p),key=key)
        for kind in ['old','new']:
            panel=res['panel'][kind+'_B'+b];assert panel['complete'] and panel['backgrounds']==t['backgrounds']+5 and panel['directions']==panel['backgrounds']*t['directions']
            if kind=='new':assert panel['causal_passed']==panel['directions'] and panel['energy_passed']==panel['backgrounds']
    assert res['enumerated']==count
    if not deep:return
    rng=random.Random(27111065);checks=0;bgcount=0;controls=0
    # All nine best-by-order candidates; new rational points, independent jet Hessians.
    for b,domain in res['domains'].items():
        B=Q(b)
        for m in domain['best_by_power'].values():
            a=Q(m['a']);c=list(map(Q,m['coefficients']));p=m['power'];low=Q(m['energy_lower']);pts=[[Q(0)]*8,[Q(1,2),0,0,0,Q(1,2),0,0,0]]
            while len(pts)<26:
                bg=[Q(rng.randint(-12,12),12) for _ in range(8)]
                if sum(v*v for v in bg)<=B:pts.append(bg)
            for bg in pts:
                H=exact_hessian(bg,c,a,r,p);assert pd(diagshift(block(H,[0,4]),low-Q(1,10**10))) and pd(diagshift(block(H,[1,2,3,5,6,7],-1),low-Q(1,10**10)));bgcount+=1
                for i in range(3):
                    u,v=[Q(rng.randint(-5,5),5) for _ in range(2)];w=1+u*u+v*v;n=[(1-u*u-v*v)/w,2*u/w,2*v/w];assert dot(n,n)==1
                    for sign in [-1,1]:
                        N=quadratic(H,null_vectors(n,sign));assert psd2(N);checks+=1
                if bg==pts[1]:
                    w=[Q(1),Q(-1)];v=[Q(1),Q(1)];K=block(H,[0,4]);G=block(H,[1,5],-1);assert quadratic(K,[w])==quadratic(G,[w]);assert quadratic(G,[v])[0][0]/quadratic(K,[v])[0][0]==Q(m['parallel_c2_reentry']);controls+=1
    # Exact rational old witness with positive energy and negative null direction.
    wit=json.loads((ROOT/'counterexample_0_10.json').read_text());bg=list(map(Q,wit['background']));n=list(map(Q,wit['direction']));assert dot(n,n)==1 and 1<dot(bg,bg)==Q(wit['norm_squared'])<=Q(3,2)
    h=exact_hessian(bg,list(map(Q,ref['coefficients'])),Q(ref['a']),r,2);N=quadratic(h,null_vectors(n,wit['sign']));assert N==[list(map(Q,row)) for row in wit['null_matrix']] and N[1][1]<0;assert pd(block(h,[0,4])) and pd(block(h,[1,2,3,5,6,7],-1))
    for b in ['3/2','2']:
        m=res['domains'][b]['selected'];h=exact_hessian(bg,list(map(Q,m['coefficients'])),Q(m['a']),r,m['power']);assert pd(block(h,[0,4])) and pd(block(h,[1,2,3,5,6,7],-1)) and psd2(quadratic(h,null_vectors(n,wit['sign'])))
    # Same energy margin as reference, using new unit-domain certificate.
    m=res['domains']['1']['selected'];old_margin=Q(ref['energy_lower']);a=(1-old_margin)/Q(m['loss_per_a']);co=[Q(x)*a/Q(m['a']) for x in m['coefficients']];s=r/3;dip=a*s*(s-r)**m['power']/(Q(1,2)+evaluate(co,s,1))
    return {'status':'VERIFIED_RATIONAL_INTERVAL_CERTIFICATES_AND_EXACT_CONTROLS','candidate_certificates':count,'exact_backgrounds':bgcount,'exact_null_checks':checks,'exact_reentry_checks':controls,'old_witness_confirmed':True,'new_models_pass_witness':2,'equal_margin_new_a':str(a),'equal_margin_dip':str(dip),'equal_margin_ratio':str(dip/Q(ref['dip_c2_at_r_over_3'])),'numeric_panel_independently_certified':False}

def main():
    assert __debug__;task,result=map(Path,sys.argv[1:3]);t=json.loads(task.read_text());res=json.loads(result.read_text());out=verify(t,res,sha(task));bad=0
    for path,value in [(('domains','1','candidates',0,'a'),'100'),(('domains','1','selected','power'),6),(('domains','2','candidates',0,'energy_lower'),'1'),(('domains','2','dip_ratio_vs_0_9'),'100'),(('domains','3/2','best_by_power','4','mix'),'4'),(('enumerated',),0),(('source_sha256',),'forged'),(('status',),'DISCOVERY')]:
        a=copy.deepcopy(res);v=a
        for k in path[:-1]:v=v[k]
        v[path[-1]]=value
        try:verify(t,a,sha(task),False)
        except (AssertionError,ValueError,KeyError,TypeError):bad+=1
        else:raise AssertionError('forgery accepted')
    out['forgeries_rejected']=bad;print(json.dumps(out,indent=2))
if __name__=='__main__':main()
