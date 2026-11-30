"""Prototype PDE functional discovery, not integrated NHC. Periodic scalar PDEs."""
import sympy as s
from pathlib import Path
import json, copy
from audit_x4 import verify, digest
U=s.symbols('u0:9'); u,v,w=U[:3]; n=len(U)
def D(p): return s.expand(sum(s.diff(p,U[i])*U[i+1] for i in range(n-1)))
def Dt(p,F):
    result=0; jet=F
    for i in range(n):
        c=s.diff(p,U[i])
        if c:result+=c*jet
        if i>=max((j for j in range(n) if p.has(U[j])),default=0):break
        jet=D(jet)
    return s.expand(result)
def encode(p):return [[str(c),list(e)] for e,c in s.Poly(p,*U).terms() if c]
def reduce(p):
    # Integrate by parts highest-jet linear terms, retaining other terms.
    p=s.expand(p); flux=0
    for j in range(n-1,0,-1):
        terms=s.Poly(p,*U).terms(); q=sum(c*s.prod(U[i]**e[i] for i in range(n) if i!=j) for e,c in terms if e[j]==1 and not any(e[j+1:]))
        if q:
            f=s.integrate(q,U[j-1]); flux+=f; p=s.expand(p-D(f))
    return s.expand(p),s.expand(flux)
def discover(F):
    # Generic dictionary; no target density or expected coefficients supplied.
    basis=[u,u**2,u**3,u**4,u**5,u**6,v**2,u*v**2,u**2*v**2,v**4,w**2,u*w**2]
    r=[reduce(Dt(p,F))[0] for p in basis]
    ex=sorted(set().union(*(set(s.Poly(p,*U).monoms()) for p in r)))
    mat=s.Matrix(len(ex),len(basis),lambda i,j:s.Poly(r[j],*U).coeff_monomial(ex[i]))
    task={'field':encode(F),'variables':n,'boundary':'periodic'}
    candidates=[('conserved',s.expand(sum(a*p for a,p in zip(q,basis)))) for q in mat.nullspace()]
    candidates += [('nonincreasing',p) for p,q in zip(basis,r) if q!=0 and all(c<0 and all(k%2==0 for k in e) for e,c in s.Poly(q,*U).terms())]
    out=[]
    for kind,p in candidates:
        rem,flux=reduce(Dt(p,F)); cert={'task_sha256':digest(task),'kind':kind,'density':encode(p),'flux':encode(flux),'dissipation':encode(-rem)}
        assert verify(task,cert),(p,rem)
        out.append({'kind':kind,'density':str(p),'flux':str(flux),'dissipation':str(-rem),'certificate':cert})
    return task,out

def main():
    fields={'NS_shear_heat':w,'viscous_Burgers':w-u*v,'KdV':-6*u*v-U[3],'anti_diffusion_control':-w,'Burgers_viscosity_1e-50':s.Rational(1,10**50)*w-u*v}
    results={}; rejected=0
    for name,F in fields.items():
        task,rows=discover(F); results[name]={'task':task,'laws':rows}
        for row in rows:
            c=row['certificate']
            for key in ['density','flux','dissipation']:
                bad=copy.deepcopy(c);bad[key].append(['1',[2]+[0]*(n-1)])
                assert not verify(task,bad);rejected+=1
        print(name,[(r['kind'],r['density'],r['dissipation']) for r in rows])
    # Transfer a genuine Burgers energy certificate to reversed/tiny-changed viscosity; rehash to defeat superficial matching.
    old=next(r['certificate'] for r in results['viscous_Burgers']['laws'] if r['density']=='u0**2')
    for nu in [-1,s.Rational(1)+s.Rational(1,10**50)]:
        task={'field':encode(nu*w-u*v),'variables':n,'boundary':'periodic'}; c=copy.deepcopy(old);c['task_sha256']=digest(task);assert not verify(task,c);rejected+=1
    result={'basis_size':12,'cases':results,'certificates':sum(len(v['laws']) for v in results.values()),'tampered_rejected':rejected,'scope':'Formal identities for smooth periodic scalar 1D solutions; NS only exact shear reduction; no existence/global regularity claim.'}
    Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2));print('summary',result['certificates'],rejected)
if __name__=='__main__':main()
