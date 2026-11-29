"""Exact rational negative witnesses for finite real symmetric PSD/PD tasks."""
import itertools,json,time
from fractions import Fraction as Q

def parse(t):
    words=t['source_text'].split()
    if words[:2]!=['p','op'] or words[2] not in ('psd','pd'):raise ValueError('unsupported')
    n=int(words[3])
    if not 1<=n<=24 or len(words)!=4+n*n:raise ValueError('size')
    a=[[Q(z) for z in words[4+i*n:4+(i+1)*n]] for i in range(n)]
    if any(a[i][j]!=a[j][i] for i in range(n) for j in range(n)):raise ValueError('symmetry')
    return words[2],a

def verify(t,c):
    kind,a=parse(t);w=json.loads(c['evidence']);n=len(a)
    if set(w)!={'vector'} or not isinstance(w['vector'],list) or len(w['vector'])!=n:return False
    if any(type(x) not in (int,str) or len(str(x))>80 for x in w['vector']):return False
    v=list(map(Q,w['vector']))
    if not any(v):return False
    value=sum(v[i]*a[i][j]*v[j] for i in range(n) for j in range(n))
    return bool(value<0 if kind=='psd' else value<=0)

def challenge(t,seconds,budget):
    from nhc import digest
    try:kind,a=parse(t)
    except (ValueError,KeyError,IndexError,TypeError,ZeroDivisionError):return None,'NOT_SUPPORTED',0
    n=len(a);stop=time.monotonic()+seconds;count=0
    def vectors():
        for i in range(n):
            v=[0]*n;v[i]=1;yield v
        for i in range(n):
            for j in range(i+1,n):
                for s in (-2,-1,1,2):
                    v=[0]*n;v[i]=1;v[j]=s;yield v
        if n<=6:yield from itertools.product((-1,0,1),repeat=n)
    for v in vectors():
        if time.monotonic()>stop or count>=budget:return None,'BUDGET_EXHAUSTED',count
        count+=1
        c={'task_sha256':digest(t),'status':'COUNTEREXAMPLE','exit_code':-1,'evidence':json.dumps({'vector':list(v)},sort_keys=True,separators=(',',':'))}
        if verify(t,c):return c,'WITNESS_CANDIDATE',count
    return None,'NO_WITNESS_FOUND',count
