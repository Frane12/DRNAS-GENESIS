"""Exact audit: independent stdlib reconstruction and jet Hessians. No generator imports."""
from fractions import Fraction as Q
from pathlib import Path
import json,sys,random,copy,hashlib,itertools
from audit_repair import variable,block,quadratic,diagshift,pd,psd2,null_vectors,dot
ROOT=Path(__file__).resolve().parent
r=Q(1,2)
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def add(a,b):return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(max(len(a),len(b)))]
def mul(a,b):
    c=[Q(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return c
def scale(a,b):return [b*x for x in a]
def trim(a):
    while len(a)>1 and not a[-1]:a.pop()
    return a
def val(a,s):
    y=Q(0)
    for c in reversed(a):y=y*s+c
    return y
def deriv(a):return [i*v for i,v in enumerate(a) if i]
def shape(B,b,nt):
    E=[(3*B**2+r*r)/4,-3*r/2,Q(3,2)];m=[B*B/4,0,-Q(1,4)] if nt=='conditional' else [B*B/4];c2=scale(add(E,scale(mul(m,add(scale(E,2),m)),b)),2)
    return [Q(0),Q(0)]+[v/Q((i+1)*(i+2)) for i,v in enumerate(trim(c2))]
def energy(p,t,h,d,j,c1,c2,b,side):
    if side=='space':
        return -2*c1+4*d*h+4*p*c2+(p+2*t)*(h*h+8*p*h)+8*t*p*p + b*(4*h*d*d+2*h*h*d*j+8*d*d*p+16*h*d*p*(p+2*t)+2*h*h*p*(p+2*t)**2)
    return -2*c1+4*d*h+16*t*p*h+2*t*p*p + b*(4*h*d*d+4*h*h*d*p+32*h*d*p*t)
def pts(B,n):return sorted({B*Q(2*i-n,n) for i in range(n+1)}|{r})
def interp(ys):
    # Newton forward differences, not the generator's symbolic expansion.
    a=[Q(0)];basis=[Q(1)];d=list(ys)
    for i in range(len(ys)):
        a=add(a,scale(basis,d[0]));basis=scale(mul(basis,[-i,1]),Q(1,i+1));d=[v-u for u,v in zip(d,d[1:])]
    return trim(a)
def bern_horner(poly,l,u):
    # Horner in Bernstein basis using endpoint affine multiplication.
    b=[poly[-1]]
    for a in reversed(poly[:-1]):
        n=len(b);b=[a+(Q(n-i,n)*l*b[i] if i<n else 0)+(Q(i,n)*u*b[i-1] if i else 0) for i in range(n+1)]
    return max(b)
def loss(B,b,nt,et,c,t):
    c1=deriv(c);c2=deriv(c1);H=Q(0);count=0
    if et=='interval':
        cut=pts(B,t['intervals'])
        for l,u in zip(cut,cut[1:]):
            P=(B-l)/2;T=(B+u)/2;h=max(abs(l-r),abs(u-r));D=max(P*P/4,P*T);J=max(3*P,P+2*T)
            e=max((3*B*B+6*x*x-6*x*r+r*r)/4 for x in [l,u]);m=B*B/4 if nt=='global' or l<=0<=u else (B*B-min(l*l,u*u))/4
            C2=2*(e+b*m*(2*e+m));C1=val(c1,l)
            for side in ('space','time'):H=max(H,energy(P,T,h,D,J,C1,C2,b,side));count+=1
    else:
        cut=pts(B,t['bernstein_intervals'])
        for sign,dtype,jtype,side in itertools.product([-1,1],[0,1],[0,1],['space','time']):
            def f(x):
                P=(B-x)/2;T=(B+x)/2;h=sign*(x-r);D=[P*P/4,P*T][dtype];J=[3*P,P+2*T][jtype]
                return energy(P,T,h,D,J,val(c1,x),val(c2,x),b,side)
            p=interp([f(Q(i)) for i in range(6)])
            assert val(p,Q(6))==f(Q(6)) and val(p,Q(-1))==f(Q(-1))
            selected=[x for x in cut if (x<=r if sign<0 else x>=r)]
            for l,u in zip(selected,selected[1:]):H=max(H,bern_horner(p,l,u));count+=1
    return H,count

def hjet(bg,m):
    a=Q(m['a']);b=Q(m['b']);c=list(map(Q,m['coefficients']));j=[variable(x,i) for i,x in enumerate(bg)];u,v=j[:4],j[4:];sg=[1,-1,-1,-1];X=sum(s*x*x for s,x in zip(sg,u));Y=sum(s*x*x for s,x in zip(sg,v));Z=sum(s*x*y for s,x,y in zip(sg,u,v));S=X+Y;D=X*Y-Z*Z
    L=S*Q(1,2)+sum(x*S**i for i,x in enumerate(c) if x)-a*(S-r)**2*D+a*b*(S-r)**2*D**2
    return [[L.h(i,k) for k in range(8)] for i in range(8)]
def verify(t,res,taskhash,deep=True):
    assert __debug__ and res['status']=='BOUNDED_MIXED_CERTIFICATES' and res['complete'] and res['source_sha256']==sha(ROOT/'mixed_action.py') and res['task_sha256']==taskhash and res['baseline_sha256']==sha(ROOT/'results_0_10.json')
    baseline=json.loads((ROOT/'results_0_10.json').read_text());margin=Q(t['margin']);n=0;key=lambda m:(Q(m['dip']),-m['bound_checks']);assert set(res['domains'])==set(map(lambda x:str(Q(x)),t['domains']))
    for k,d in res['domains'].items():
        B=Q(k);rows=d['candidates'];seen=set();expected=set(itertools.product(map(Q,t['betas']),['global','conditional'],['interval','bernstein']));assert len(rows)==len(expected)
        for m in rows:
            beta,nt,et=Q(m['beta']),m['null_tactic'],m['energy_tactic'];assert (beta,nt,et) in expected-seen;seen.add((beta,nt,et));n+=1;b=beta/B**2;c=shape(B,b,nt)
            assert 0<=beta<=1 and 1<=B<=3 and Q(m['root'])==r and Q(m['B'])==B and Q(m['b'])==b
            H,checks=loss(B,b,nt,et,c,t);assert H>0;a=min(Q(1),(1-margin)/H);co=scale(c,a);u=r/3;dip=a*u*(u-r)**2/(Q(1,2)+val(deriv(co),u))
            assert list(map(Q,m['coefficients']))==co and Q(m['loss'])==H and m['bound_checks']==checks and Q(m['a'])==a and Q(m['energy_lower'])==1-a*H>=margin and Q(m['dip'])==dip
        assert d['best']==max(rows,key=key) and d['best_mixed']==max((m for m in rows if Q(m['b'])>0),key=key) and d['best_interval']==max((m for m in rows if m['energy_tactic']=='interval'),key=key)
        assert d['baseline']==dict(baseline['domains'][k]['selected'],b='0') and Q(d['baseline']['energy_lower'])==margin
        for field,ratio in [('best','ratio'),('best_mixed','mixed_ratio')]:assert Q(d[ratio])==Q(d[field]['dip'])/Q(d['baseline']['dip_c2'])
        for name in ['best','mixed','old']:
            p=res['panel'][k+'/'+name];assert p['complete'] and p['backgrounds']==t['backgrounds']+4 and p['directions']==p['passed']==p['backgrounds']*t['directions']
    assert n==res['enumerated']
    if not deep:return
    rng=random.Random(271127112);checks=0;bgcount=0;reentries=0
    for k,d in res['domains'].items():
        B=Q(k)
        for name in ('best','best_mixed'):
            m=d[name];low=Q(m['energy_lower']);pts0=[[Q(0)]*8,[Q(1,2),0,0,0,Q(1,2),0,0,0]]
            while len(pts0)<18:
                bg=[Q(rng.randint(-12,12),12) for _ in range(8)]
                if dot(bg,bg)<=B:pts0.append(bg)
            for bg in pts0:
                H=hjet(bg,m);K=block(H,[0,4]);G=block(H,[1,2,3,5,6,7],-1);assert pd(diagshift(K,low-Q(1,10**10))) and pd(diagshift(G,low-Q(1,10**10)));bgcount+=1
                for i in range(3):
                    u,v=[Q(rng.randint(-5,5),5) for _ in range(2)];w=1+u*u+v*v;nvec=[(1-u*u-v*v)/w,2*u/w,2*v/w];assert dot(nvec,nvec)==1
                    for sign in [-1,1]:assert psd2(quadratic(H,null_vectors(nvec,sign)));checks+=1
                if bg==pts0[1]:
                    v=[Q(1),Q(-1)];assert quadratic(K,[v])==quadratic(block(H,[1,5],-1),[v]);reentries+=1
    return dict(status='VERIFIED_EXACT_CERTIFICATES_AND_CONTROLS',certificates=n,exact_backgrounds=bgcount,exact_null_checks=checks,reentries=reentries,numeric_panel_independently_certified=False)
def main():
    task,result=map(Path,sys.argv[1:3]);t=json.loads(task.read_text());res=json.loads(result.read_text());out=verify(t,res,sha(task));bad=0
    # Mutations are detected without rerunning the numeric panel.
    for path,value in [(('domains','1','candidates',0,'a'),'100'),(('domains','1','candidates',0,'loss'),'0'),(('domains','1','candidates',0,'coefficients',2),'100'),(('domains','1','best_mixed','b'),'0'),(('domains','2','mixed_ratio'),'99'),(('enumerated',),0),(('status',),'DISCOVERY'),(('source_sha256',),'forged')]:
        v=copy.deepcopy(res);x=v
        for k in path[:-1]:x=x[k]
        x[path[-1]]=value
        try:verify(t,v,sha(task),False)
        except (AssertionError,ValueError,KeyError,TypeError):bad+=1
        else:raise AssertionError('forgery accepted')
    out['forgeries_rejected']=bad;print(json.dumps(out,indent=2))
if __name__=='__main__':main()
