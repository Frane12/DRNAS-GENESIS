"""Independent arithmetic verifier; representation profiles + gravity elimination.
Never imports the generator. All calculations use exact integer arithmetic.
"""
from itertools import combinations_with_replacement,product
from spectrum_domain import parse,REPS,MAX_RESULTS
from nhc import digest
# Independently encode (SU3 cubic, 2T3*d2, 2T2*d3, dimension, doublet count).
DATA={'s':(0,0,0,1,0),'l':(0,0,1,2,1),'c':(1,1,0,3,0),'q':(2,2,3,6,3),'cb':(-1,1,0,3,0),'qb':(-2,2,3,6,3)}
CONJ={'s':'s','l':'l','c':'cb','cb':'c','q':'qb','qb':'q'}

def residual(t,rows):
    a=b=c=d=e=w=0
    for r,z in rows:
        A,B,C,D,W=DATA[r];a+=A;b+=B*z;c+=C*z;d+=D*z;e+=D*z*z*z;w+=W
    mass=False
    if t['chiral']:
        for i,(r,z) in enumerate(rows):
            if r=='s' and z==0:mass=True
            for s,y in rows[i+1:]:
                if s==CONJ[r] and y==-z:mass=True
    return {'su3_cubic':a,'su3_mixed':b,'su2_mixed':c,'gravity_mixed':d,'abelian_cubic':e,'witten':w%2,'bare_mass':int(mass),
            'no_color':int(t['require_color'] and all(r in ('s','l') for r,z in rows)),
            'no_weak':int(t['require_weak'] and all(r in ('s','c','cb') for r,z in rows)),
            'no_charge':int(t['require_charged'] and all(z==0 for r,z in rows))}

def yukawa(t,rows):
    # Explicit allowed unordered SU(3)xSU(2) pairs with scalar color-singlet doublet.
    allowed={frozenset(('s','l')),frozenset(('c','qb')),frozenset(('cb','q'))}
    h=t['higgs_charge'];answer=[]
    for i,(r,z) in enumerate(rows):
        for j,(s,y) in enumerate(rows):
            if j<=i or frozenset((r,s)) not in allowed:continue
            if z+y==h:answer.append([i,j,-1])
            if z+y==-h:answer.append([i,j,1])
    return answer

def enumerate_all(t,cat):
    reps=tuple(r for r in REPS if r in t['reps']);charges=sorted(t['charges']);allowed=set(charges);n=t['n'];out=[]
    indices={x:i for i,x in enumerate(cat)}
    for profile in combinations_with_replacement(reps,n):
        A,B,C,D,W=zip(*(DATA[r] for r in profile))
        if sum(A) or sum(W)%2:continue
        if t['require_color'] and not any(B):continue
        if t['require_weak'] and not any(C):continue
        # Enumerate first n-1 charges; last determined uniquely by gravitational anomaly.
        same=[i for i in range(1,n-1) if profile[i]==profile[i-1]]
        for zs in product(charges,repeat=n-1):
            if any(zs[i]<zs[i-1] for i in same):continue
            num=-sum(w*z for w,z in zip(D,zs));last,rem=divmod(num,D[-1])
            if rem or last not in allowed or (n>1 and profile[-2]==profile[-1] and last<zs[-1]):continue
            zz=zs+(last,)
            if sum(w*z for w,z in zip(B,zz)) or sum(w*z for w,z in zip(C,zz)) or sum(w*z**3 for w,z in zip(D,zz)):continue
            rows=list(zip(profile,zz))
            if any(residual(t,rows).values()):continue
            out.append((tuple(indices[x] for x in rows),{'fields':[list(x) for x in rows],'yukawa_edges':yukawa(t,rows)}))
            if len(out)>MAX_RESULTS:return None
    return [x[1] for x in sorted(out)]

def verify(t,c):
    cat,ids=parse(t)
    if c['task_sha256']!=digest(t):return False
    status=c['status']
    if ids is None:
        if status!='FINITE_SPECTRUM_SET_CERTIFIED':return False
        expected=enumerate_all(t,cat)
        return expected is not None and expected==c['spectra']
    rows=[cat[i] for i in ids];v=residual(t,rows)
    if status=='SPECTRUM_CERTIFIED':return not any(v.values()) and c['yukawa_edges']==yukawa(t,rows)
    if status=='SPECTRUM_REFUTED':
        k,x=c['witness'];return x!=0 and v.get(k)==x
    return False
