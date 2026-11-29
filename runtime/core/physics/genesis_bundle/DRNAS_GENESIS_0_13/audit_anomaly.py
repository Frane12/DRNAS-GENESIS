"""Independent rational auditor; representation multiplicities, own elimination,
polynomial multiplication. Does not import generator or SymPy."""
from fractions import Fraction as Q
from collections import defaultdict
from anomaly_domain import parse,rat,req

def rows(names,cs):
    # (color dimension, weak dimension); fundamental and dual share quadratic index.
    reps={'Q':(3,2),'Uc':(3,1),'Dc':(3,1),'L':(1,2),'Ec':(1,1),'Nc':(1,1),'H':(1,2)}
    weight=[reps[n][0]*reps[n][1] if n!='H' else 0 for n in names]
    C={
      'su3_mixed':[reps[n][1] if reps[n][0]==3 and n!='H' else 0 for n in names],
      'su2_mixed':[reps[n][0] if reps[n][1]==2 and n!='H' else 0 for n in names],
      'gravity_mixed':weight}
    specs={'up':('Q','Uc','H'),'down':('Q','Dc','-H'),'lepton':('L','Ec','-H'),'dirac':('L','Nc','H'),'majorana':('Nc','Nc')}
    for c in cs:C[c]=[specs[c].count(n)-specs[c].count('-'+n) for n in names]
    return C,weight

def residuals(names,cs,z):
    C,w=rows(names,cs);out={k:sum(a*b for a,b in zip(r,z)) for k,r in C.items()};out['abelian_cubic']=sum(a*b**3 for a,b in zip(w,z));return out

def rref(A,n):
    M=[[Q(x) for x in a] for a in A];p=[];k=0
    for j in range(n):
        i=next((i for i in range(k,len(M)) if M[i][j]),None)
        if i is None:continue
        M[k],M[i]=M[i],M[k];v=M[k][j];M[k]=[x/v for x in M[k]]
        for i in range(len(M)):
            if i!=k:
                v=M[i][j];M[i]=[a-v*b for a,b in zip(M[i],M[k])]
        p.append(j);k+=1
    return M,p

def verify(t,c):
    try:
        names,cs,z=parse(t);C,w=rows(names,cs);n=len(names);status=c['status']
        if z is not None:
            d=residuals(names,cs,z)
            if status=='CHARGE_ASSIGNMENT_CERTIFIED':return all(v==0 for v in d.values())
            if status=='CHARGE_ASSIGNMENT_REFUTED':
                key,value=c['witness'];return key in d and d[key]!=0 and rat(value)==d[key]
            return False
        if status!='CHARGE_FAMILY_CERTIFIED':return False
        R,piv=rref(C.values(),n);free=[i for i in range(n) if i not in piv];d=len(free)
        if c['free_columns']!=free or len(c['basis'])!=d:return False
        B=[]
        for j,raw in enumerate(c['basis']):
            if len(raw)!=n:return False
            b=list(map(rat,raw));expected=[Q(0)]*n;expected[free[j]]=Q(1)
            for k,i in enumerate(piv):expected[i]=-R[k][free[j]]
            if b!=expected:return False
            B.append(b)
        poly=defaultdict(Q)
        for i,a in enumerate(w):
            if not a:continue
            for j in range(d):
                for k in range(d):
                    for l in range(d):
                        exp=[0]*d
                        for s in (j,k,l):exp[s]+=1
                        poly[tuple(exp)]+=a*B[j][i]*B[k][i]*B[l][i]
        expected=[[str(v),list(e)] for e,v in sorted(poly.items()) if v]
        if c['cubic']!=expected:return False
        fac=c['factorization']
        if not fac:return True  # no claim of irreducibility or full decomposition
        if not expected or len(fac)!=2:return False
        scale,vs=fac;scale=rat(scale)
        if not scale or len(vs)!=3:return False
        product={(0,)*d:scale}
        for v in vs:
            if len(v)!=d:return False
            v=list(map(rat,v))
            if not any(v):return False
            out=defaultdict(Q)
            for e,a in product.items():
                for j,b in enumerate(v):
                    ex=list(e);ex[j]+=1;out[tuple(ex)]+=a*b
            product=out
        return {e:a for e,a in product.items() if a}=={e:a for e,a in poly.items() if a}
    except (ValueError,TypeError,KeyError,IndexError,ArithmeticError):return False
