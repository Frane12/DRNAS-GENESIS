
"""Exact rational finite Fourier panel, full quadratic output. No CDCL.
The panel is exploratory (selected after a floating point search), not a blind test.
Each case covers all positive real nu with H>0 analytically.
"""
from fractions import Fraction as Q
import itertools, json, math, sys
SEEDS = [{"ks":[[1,0,0],[0,1,1],[1,1,1],[1,0,1],[2,1,2],[0,0,1]],"x":[-8,-3,3,4,-3,0,2,0,-18416,14913,-8270,6495,2270,22572,2785,31578,-4614,3988,861,-844,0,1,2,-1]},{"ks":[[0,0,1],[0,1,0],[1,0,0],[1,1,0],[1,0,1],[0,1,1],[1,1,1],[2,1,1]],"x":[-2,-3,1,1,0,1,0,0,-1447,-1088,37960,33188,0,-1,-2,1,-1,0,1,2,5585,395,9674,638,5449,601,10480,1090,3645,-29,7570,-87]},{"ks":[[0,0,1],[0,1,0],[1,0,0],[1,1,0],[1,0,1],[0,1,1],[1,1,1],[2,1,1],[2,1,0],[1,2,1],[1,1,2],[2,2,2]],"x":[-366,-355,476,457,-7,-8,0,-2,11,1,3,-1,-1925,-28158,1265,41221,45,17,10,-23,-21,-13,3,-26,-172,-234,-211,-208,-6,-1,-23,-32,-1,1,-7,0,-7,-11,-8,8,-7820,-5132,-10711,-6376,82,312,5720,3541]},{"ks":[[1,0,0],[0,2,1],[1,2,1],[1,3,1],[2,5,2],[1,1,0]],"x":[-19,-10,-62,-26,-3,-1,2,0,-39079,21286,8048,-4441,21217,-6148,22340,-6417,5600,-1007,-8021,1464,-19,-13,28,16]}]
THRESHOLDS = [Q('0.9'),Q('0.75'),Q('0.5'),Q('0.25'),Q('0.1'),Q('0.01'),Q(0)]
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
def scale(s,a): return tuple(s*x for x in a)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sub(a,b): return add(a,neg(b))
def norm(a): return dot(a,a)
def cvadd(a,b): return add(a[0],b[0]),add(a[1],b[1])
def cvconj(a): return a[0],neg(a[1])
def cvs(s,a): return scale(s,a[0]),scale(s,a[1])
def cvcross(a,b): return sub(cross(a[0],b[0]),cross(a[1],b[1])),add(cross(a[0],b[1]),cross(a[1],b[0]))
def cvnorm(a): return norm(a[0])+norm(a[1])
def cvdot(a,b): return dot(a[0],b[0])+dot(a[1],b[1])
ZERO=((0,0,0),(0,0,0))
def field(ks,x):
    u={}
    for j,k in enumerate(ks):
        k=tuple(k); p=cross(k,(1,0,0))
        if not norm(p): p=cross(k,(0,1,0))
        q=cross(k,p)
        v=add(scale(Q(x[4*j],1000),p),scale(Q(x[4*j+1],1000),q)),add(scale(Q(x[4*j+2],1000),p),scale(Q(x[4*j+3],1000),q))
        assert cvnorm(v)>0 and k not in u and neg(k) not in u
        assert dot(k,v[0])==dot(k,v[1])==0
        u[k]=v;u[neg(k)]=cvconj(v)
    # wavevector network connected via nontrivial triads (signed support)
    seen={tuple(ks[0])}; edges=[]
    for a,b in itertools.combinations(u,2):
        c=add(a,b)
        if c in u and c!=a and c!=b and a!=neg(b): edges.append({a,b,c,neg(a),neg(b),neg(c)})
    for _ in u:
        for edge in edges:
            if edge & seen:seen |= edge
    assert seen==set(u), ('disconnected',ks)
    return u
def project(k,v):
    if not norm(k): return v
    return tuple(sub(a,scale(Q(dot(k,a),norm(k)),k)) for a in v)
def exact(ks,x):
    u=field(ks,x)
    w={k:(neg(cross(k,v[1])),cross(k,v[0])) for k,v in u.items()}
    lamb={}; adv={}
    for p,v in u.items():
        for q,z in u.items():
            k=add(p,q)
            lamb[k]=cvadd(lamb.get(k,ZERO),cvcross(v,w[q]))
            # independent convection route -P[(u dot grad)u].
            dr,di=dot(v[0],q),dot(v[1],q)
            z_adv=add(scale(di,z[0]),scale(dr,z[1])),sub(scale(di,z[1]),scale(dr,z[0]))
            adv[k]=cvadd(adv.get(k,ZERO),z_adv)
    b={k:project(k,v) for k,v in lamb.items()}
    for k in b:
        assert b[k]==project(k,adv[k])
        assert b[k]==cvconj(b[neg(k)])
        assert dot(k,b[k][0])==dot(k,b[k][1])==0
    assert b[(0,0,0)]==ZERO
    U=sum(cvnorm(v) for v in u.values()); Z=sum(norm(k)*cvnorm(v) for k,v in u.items()); A=sum(norm(k)**2*cvnorm(v) for k,v in u.items())
    B=sum(cvnorm(v) for v in b.values()); C=A-Z*Z/U
    P=sum(norm(k)*cvdot(v,b[k]) for k,v in u.items())
    assert sum(cvdot(v,b[k]) for k,v in u.items())==0
    assert C>=0 and P*P<=B*C
    B_out=sum(cvnorm(v) for k,v in b.items() if k not in u)
    return dict(U=U,Z=Z,A=A,B=B,C=C,P=P,B_out=B_out,outputs=len(b),nonzero_outputs=sum(cvnorm(v)>0 for v in b.values()))
def delta(s,nu): return 1-4*nu*s['P']/s['B']+4*nu*nu*s['C']/s['B']
def optimum(s):
    if s['P']<=0 or s['B']<=0 or s['C']<=0: return None,False,None
    v=s['P']/(2*s['C']); top=s['P']/s['A']; attained=v<top
    v=min(v,top)
    return delta(s,v),attained,v
def witness(s,eps):
    d,att,v=optimum(s)
    if d is None or d>eps or (d==eps and not att): return None
    if att: nu=v
    else:
        # prefer a clear H>0 margin, then halve the distance to boundary until qualifies
        nu=Q(19,20)*v
        while delta(s,nu)>eps: nu=(nu+v)/2
    H=s['P']-nu*s['A']; loss=delta(s,nu)
    assert H>0 and loss<=eps
    assert H==s['B']/(4*nu)-nu*s['Z']**2/s['U']-loss*s['B']/(4*nu)
    return dict(nu=nu,H=H,delta=loss,H_over_P=H/s['P'])
def generate():
    # 4 supports x 8 configurations: all modes active, both complex polarizations,
    # phase rotation, amplitude perturbation, and integer shear of geometry.
    data=[]
    for i,seed in enumerate(SEEDS):
        for j in range(8):
            ks=[tuple(k) for k in seed['ks']];x=seed['x'][:]
            if j==1:x[0]+=3
            if j==2:x[5]-=4
            if j==3:x[10]+=17
            if j==4:x[8:12]=scale(-1,x[8:12])
            if j==5:x[4:8]=[-x[6],-x[7],x[4],x[5]]
            if j==6:ks=[(a+c,b,c) for a,b,c in ks]
            if j==7:ks=[(a,b+c,c) for a,b,c in ks];x[2]+=7
            d=exact(ks,x); inf,att,v=optimum(d)
            data.append(dict(id=8*i+j,ks=ks,x=x,stats=d,inf=inf,attained=att,optimal_endpoint=v))
    return data
def clause(i,bits): return tuple(-(j+1) if i>>j&1 else j+1 for j in range(bits))
def rup_proof(bits):
    # resolve each pair differing in least remaining bit; each resolvent is RUP
    return [tuple(-(j+1) if i>>(j-k)&1 else j+1 for j in range(k,bits)) for k in range(1,bits+1) for i in range(1<<(bits-k))]
def check_rup(initial,proof):
    clauses=list(initial)
    for c in proof:
        assignment={abs(l):l<0 for l in c}
        while True:
            conflict=False;changed=False
            for d in clauses:
                if any(abs(l) in assignment and assignment[abs(l)]==(l>0) for l in d):continue
                pending=[l for l in d if abs(l) not in assignment]
                if not pending:conflict=True;break
                if len(pending)==1: assignment[abs(pending[0])]=pending[0]>0;changed=True
            if conflict:break
            if not changed:raise AssertionError(('not RUP',c))
        clauses.append(c)
    assert proof[-1]==()
def panel():
    cases=generate();bits=math.ceil(math.log2(len(cases))); certs=[]
    assert len(cases)==1<<bits
    for eps in THRESHOLDS:
        valid=[]
        for c in cases:
            w=witness(c['stats'],eps)
            if w is not None: valid.append(dict(id=c['id'],**w))
        ids={v['id'] for v in valid};cnf=[clause(i,bits) for i in range(1<<bits) if i not in ids]
        # independent SAT clause checks, exhaustive assignment truth table, and RUP proofs.
        for i in range(1<<bits):
            sat=all(any(bool(i>>(abs(l)-1)&1)==(l>0) for l in c) for c in cnf)
            assert sat==(i in ids)
        proof=[]
        if not valid:proof=rup_proof(bits);check_rup(cnf,proof)
        certs.append(dict(eps=eps,verdict='SAT' if valid else 'UNSAT',valid_count=len(valid),best=min(valid,key=lambda w:w['delta']) if valid else None,cnf='p cnf %s %s\n'%(bits,len(cnf))+'\n'.join(' '.join(map(str,c))+' 0' for c in cnf)+'\n',rup='\n'.join(' '.join(map(str,c))+' 0' for c in proof)+'\n' if proof else None))
    return dict(cases=cases,certificates=certs,scope='32 finite rational fields with all real viscosities; exploratory panel')
if __name__=='__main__':print(json.dumps(panel(),default=str,separators=(',',':')))

