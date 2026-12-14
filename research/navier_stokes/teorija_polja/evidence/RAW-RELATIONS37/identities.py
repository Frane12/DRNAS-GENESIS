"""Exact full-convolution tests of energy, normalized shape, moments and Gram relations."""
from bounds import HERE,prev,F,Q,json,sys,q2
from focus import PARENT
from itertools import product
from collections import defaultdict
Z=prev.Z6
dot=prev.dot

def scale(a,u):
    return {k:tuple(a*x for x in v) for k,v in u.items()}

def lin(*parts):
    out={}
    for c,u in parts:
        prev.addraw(out,scale(c,u))
    return {k:v for k,v in out.items() if any(v)}

def curl(u):
    return {k:tuple(-x for x in prev.cross(k,v[3:]))+prev.cross(k,v[:3]) for k,v in u.items()}

def diag(u,f):
    return {k:tuple(f(q2(k))*x for x in v) for k,v in u.items()}

def lap(u):return diag(u,lambda s:s)

def ip(u,v):
    return sum((dot(x,v[k]) for k,x in u.items() if k in v),F(0))

def norm(u):return ip(u,u)

def proj(u):
    out={}
    for k,v in u.items():
        if not q2(k):continue
        y=tuple(F(x,q2(k)) for x in prev.proj(k,v))
        if any(y):out[k]=y
    prev.field_check(out)
    return out

def nonlinear(u):
    # Ordered advection against a separate u cross curl(u) calculation.
    out=proj(prev.direct_raw([u],0))
    alt=defaultdict(lambda: [0]*6)
    w=curl(u)
    for k,a in u.items():
        for l,b in w.items():
            dest=alt[prev.addq(k,l)]
            for p,q,j,s in ((0,0,0,1),(3,3,0,-1),(0,3,3,1),(3,0,3,1)):
                for i,x in enumerate(prev.cross(a[p:p+3],b[q:q+3])):dest[i+j]+=s*x
    assert out==proj(alt)
    return out

def check(tag,u,nu,K):
    prev.field_check(u);nu=F(nu)
    w=curl(u);A=lap(u)
    assert curl(w)==A
    N=nonlinear(u);rhs=lin((1,N),(-nu,A))
    m=norm(u);D=norm(w);J=norm(A);h=ip(w,u)
    assert m>0 and D==ip(A,u)
    assert ip(u,N)==ip(w,N)==0
    P=ip(A,N);rho=D/m;eta=h/m
    W=J/m-rho**2;U=rho-eta**2;cov=ip(w,A)/m-eta*rho
    assert W>=0 and U>=0 and cov**2<=W*U
    md=2*ip(u,rhs);Dd=2*ip(A,rhs);hd=2*ip(w,rhs)
    assert md==-2*nu*D and Dd==2*(P-nu*J)
    rd=(Dd-rho*md)/m;ed=(hd-eta*md)/m
    R=lin((1,A),(-rho,u));z=lin((1,w),(-eta,u))
    tangent=lin((1,rhs),(nu*rho,u))
    assert tangent==lin((1,N),(-nu,R)) and ip(tangent,u)==0
    assert norm(R)==m*W and norm(z)==m*U
    assert rd==2*(P/m-nu*W)==2*ip(R,tangent)/m
    assert ed==-2*nu*cov and rd-2*eta*ed==2*(P/m-nu*(W-2*eta*cov))
    assert (Dd*m+D*md-2*h*hd)==2*m*md*U+m*m*(rd-2*eta*ed)
    beta=cov/U if U else F(0)
    y=lin((1,R),(-beta,z))
    rem=W-beta*cov
    assert ip(u,y)==ip(w,y)==0 and norm(y)==m*rem
    assert ip(y,N)==P and P**2<=norm(N)*m*rem
    assert 2*nu*m*rd==norm(N)-norm(lin((1,N),(-2*nu,y)))-4*nu**2*m*beta*cov
    assert 2*nu*Dd==norm(N)-norm(lin((1,N),(-2*nu,A)))
    # f(A) relations and high-sector Gram evolution, including exchange.
    for f in (lambda s:F(1),lambda s:F(s),lambda s:F(s,s+K*K),
              lambda s:F(s>K*K),lambda s:F(1,s+K*K)):
        v=diag(u,f);mean=ip(v,u)/m
        lhs=(2*ip(v,rhs)-mean*md)/m
        assert lhs==2*ip(v,N)/m-2*nu*(ip(v,A)/m-mean*rho)
    v={k:x for k,x in u.items() if q2(k)>K*K}
    C=curl(v);L=lap(v)
    M=norm(v);H=ip(v,C);B=norm(C);Jv=norm(L)
    G=lin((M,L),(-2*H,C),(B,v))
    Ydot=2*(B*ip(v,rhs)+M*ip(L,rhs)-2*H*ip(C,rhs))
    diss=B**2+M*Jv-2*H*ip(C,L)
    assert diss>=0 and Ydot/2==ip(G,N)-nu*diss
    if M:
        defect=lin((1,C),(-H/M,v))
        assert diss==B*norm(defect)+M*norm(curl(defect))
        internal=proj(prev.direct_raw([v],0))
        flux=lin((1,N),(-1,internal))
        assert ip(G,N)==M*ip(L,internal)+ip(G,flux)
    return dict(tag=tag,nu=nu,m=m,Z=D/2,P=P,Zdot=Dd/2,rho=rho,rhodot=rd,
                U=U,W=W,cov=cov,force2=norm(N),gram_source=ip(G,N),
                modes=len(u),outputs=len(N))

def waves(terms):
    out={}
    for k,v in terms:
        for i in (-1,1):
            out[tuple(i*x for x in k)]=(0,0,0)+tuple(-i*F(x,2) for x in v)
    return out

def phase(eps):
    return waves([((1,0,0),(0,1,0)),((0,1,0),(0,0,1)),
                  ((0,0,1),(1,0,0)),((1,1,0),(0,0,-eps))])

def shell(eps):
    return waves([((2,1,0),(-1,2,1)),((2,-1,0),(1,2,eps)),
        ((1,0,2),(0,F(1,4),0)),((1,0,-2),(0,F(1,4),0))])

def run():
    tested=[]
    for case in json.loads((PARENT/'protocol.json').read_text())['cases']:
        v=prev.initial_general(case)
        K=case['K'];nu=F(case['nu'])
        tested.append(check(case['id'],scale(F(1,Q),v),nu,K))
        # Nontrivial additional state, not an enclosure of a later true solution.
        s=prev.first_support(v,12)
        h=prev.nextcoef(v,prev.raw_sym(v,v,True),s,F(1,10),nu,0)
        e=lin((F(1,Q),v),(F(1,Q),h))
        tested.append(check(case['id']+'-perturbed',e,nu,K))
    examples=[]
    for nu in (F(1,4),F(1,16)):
        pair=[check('phase'+str(e),phase(e),nu,1) for e in (1,-1)]
        for r,e in zip(pair,(1,-1)):
            assert (r['m'],r['Z'],r['P'],r['rho'],r['W'])==(2,F(5,4),F(e,4),F(5,4),F(3,16))
            assert r['rhodot']==F(e,4)-F(3,8)*nu and r['Zdot']==F(e,4)-F(7,2)*nu
        assert pair[0]['force2']==pair[1]['force2']
        examples.extend(pair)
    for eps in (1,-1):
        u=shell(eps);N=nonlinear(u);nu=F(1,50)
        v=lin((1,N),(-nu,lap(u)))
        dN=proj(prev.direct_raw([u,v],1))
        r=check('shell'+str(eps),u,nu,2)
        r['Pdot']=ip(lap(v),N)+ip(lap(u),dN)
        assert not r['W'] and not r['P'] and not r['rhodot']
        assert r['Pdot']==ip(lin((1,lap(N)),(-5,N)),N)==F(-2039 if eps==1 else 30217,336)
        r['rhoddot']=2*r['Pdot']/r['m']
        examples.append(r)
    e={(0,0,1):(F(1,2),0,0,0,F(1,2),0)}
    e[(0,0,-1)]=prev.conj(e[(0,0,1)])
    single=check('Beltrami',e,F(1,50),1)
    assert single['U']==single['W']==single['P']==single['force2']==0
    examples.append(single)
    summary=dict(states=len(tested)+len(examples),seeded=len(tested)//2,
             active_P=sum(bool(r['P']) for r in tested),active_Gram=sum(bool(r['gram_source']) for r in tested),
             phase_slopes=[str(r['rhodot']) for r in examples[:4]],
             shell_Pdot=[str(r['Pdot']) for r in examples[4:6]])
    data=dict(summary=summary,examples=examples,tests=tested)
    blob=json.dumps(data,sort_keys=True,default=str,indent=2)+'\n'
    (HERE/'identities.json').write_text(blob)
    print('IDENTITY_RESULT',json.dumps(summary),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    run()
