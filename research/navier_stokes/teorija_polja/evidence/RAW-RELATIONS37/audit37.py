"""Different quadrature and direct spectral weights. Check selected endpoint enclosures."""
from bounds import inputs,prev,HERE,OLD,sys,json,Q,F,q2
from decimal import Decimal as D, localcontext

def dec(x):
    v=F(x)
    return D(v.numerator)/D(v.denominator)

def ref_polys(key,n):
    c,start,s=inputs(key)
    nu=F(c['nu']);h=1/(128*nu*c['K']**2)
    for _ in range(n):
        p=[start]
        for j in range(3):
            p.append(prev.nextcoef(p[j],prev.coeffraw(p,j),s,h,nu,j))
        yield p
        d={}
        for a in p:prev.addraw(d,a)
        start={q:x for q,x in d.items() if any(x)}

def points(pol):
    # Closed seven-point Newton-Cotes integrates degree six exactly.
    Dsum=Jsum=0
    for i,w in enumerate((41,216,27,272,27,216,41)):
        ints={}
        for j,p in enumerate(pol):
            for q,v in p.items():
                y=ints.setdefault(q,[0]*6)
                for k in range(6):y[k]+=v[k]*i**j*6**(3-j)
        for q,x in ints.items():
            n=sum(t*t for t in x)
            Dsum+=w*n*q2(q)
            Jsum+=w*n*q2(q)**2
    den=840*Q**2*6**6
    m,d=0,0
    end={}
    for q,x in ints.items():
        wt=F(sum(t*t for t in x),6**6*Q**2)
        end[q]=wt
        m+=wt;d+=wt*q2(q)
    return F(Dsum,den),F(Jsum,den),end,m,d

def check(key,polys):
    record=json.loads((HERE/(key+'.json')).read_text())
    cert=json.loads((OLD/(key+'.json')).read_text())
    n=len(record['rows'])
    targets=[record['rows'][i-1] for i in sorted(set((12,n)))]
    assert n==cert['routes']['combined']['completed']
    E0=dec(record['E0']);Z0=dec(record['Z0'])
    nu=dec(cert['case']['nu']);totals={}
    for z in targets:
        for side in ('lower','upper'):
            totals[z['step'],side]=D(0)
    done=[]
    for j,p in enumerate(polys,1):
        dv,jv,ends,m,d=points(p)
        boxes=prev.refbox(p)
        cell=cert['cells'][j-1];t=cert['routes']['combined']['trace'][j-1]
        geom=cell['geometry']['gram']
        B=dec(t['peak']);A=dec(geom['A']);h=dec(cell['dt'])
        a=dec(geom['a_end']);b=dec(t['end'])
        for z in targets:
            if j>z['step']:continue
            for side in ('lower','upper'):
                l=dec(z['lambda_'+side])
                c1=c2=D(0)
                for q,v in boxes.items():
                    s=D(q2(q));f=(dec(v)*(s-l))**2*s
                    c1+=f;c2+=s*f
                mixed=2*min(c1.sqrt()*B,c2.sqrt()*A)
                cost=nu*(dec(jv)-l*dec(dv))
                if side=='lower':
                    cost-=nu*(mixed+min(l*l*A*A/4,max(D(0),l-1)*B*B))
                else:
                    S=dec(z['share'])
                    x=max(D(1),(D(6)/7*B*3/(4*nu*(1-S)))**2)
                    gamma=2/D(3).sqrt()
                    coef=gamma*dec(geom['g'])+D(6)/7*B*x*x.sqrt()-(1-S)*nu*x*x
                    rhs=max(D(0),coef)*B*B+dec(cell['r1'])*B+min(dec(geom['H'])*A*B,dec(cell['m'])*A*A)
                    cost+=nu*mixed+rhs/S
                totals[z['step'],side]+=h*cost
                if j!=z['step']:continue
                c=sum(dec(v)*(q2(q)-l)**2 for q,v in ends.items())
                v=sum(dec(f)*(q2(q)-l)**2/q2(q) for q,f in ends.items())
                lin=min(c.sqrt()*a,v.sqrt()*b)
                center=(dec(d)-l*dec(m))/2-(Z0-l*E0)
                estimate=center+totals[z['step'],side]
                reported=dec(z['P_integral'][int(side=='upper')])
                if side=='lower':
                    assert reported<=estimate-lin-max(D(0),l-1)*a*a/2+D('1e-60')
                else:assert reported>=estimate+lin-D('1e-60')
                done.append((j,side))
    assert len(done)==2*len(targets)
    print('independent endpoints',key,done,flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    with localcontext() as ctx:
        ctx.prec=85
        for key in sys.argv[1:]:
            n=len(json.loads((HERE/(key+'.json')).read_text())['rows'])
            check(key,ref_polys(key,n))
