"""Sign changes on Fourier pairs preserve the complete modal powers and vorticity covariance."""
from fractions import Fraction as F
import json
from math import sqrt
from pathlib import Path
import sys
from localized import coefficients,cross,dot

def twins():
    den,U=coefficients(5,2)
    modes=list(U); index={k:i for i,k in enumerate(modes)}
    tests={'original':lambda k:False}
    tests.update({f'abs_{axis}_ge_{c}':lambda k,i=i,c=c:abs(k[i])>=c for i,axis in enumerate('xyz') for c in (3,4,5,6)})
    sign=[[(-1 if fn(k) else 1) for k in modes] for fn in tests.values()]
    omega={k:tuple(-v for v in cross(k,u)) for k,u in U.items()}
    w_work=[0]*len(tests)
    by_count=[0]*4
    marked=[abs(k[0])>=5 for k in modes]
    assert max(abs(k[0]) for k in modes) == 7
    assert all(dot(k, u) == 0 for k,u in U.items())
    for (x,y,z),om in omega.items():
        i=index[x,y,z]
        for j,k in enumerate(modes):
            r=(-x-k[0],-y-k[1],-z-k[2])
            h=index.get(r)
            if h is None:continue
            val=-dot(om,U[k])*dot(k,omega[r])
            if not val:continue
            by_count[sum((marked[i],marked[j],marked[h]))]+=val
            for s,sgn in enumerate(sign):
                w_work[s]+=sgn[i]*sgn[j]*sgn[h]*val
    E=F(sum(dot(v,v) for v in U.values()),2*den**2)
    Z=F(sum(dot(v,v) for v in omega.values()),2*den**2)
    Q=F(sum(dot(k,k)*dot(v,v) for k,v in omega.items()),den**2)
    amp2=F(309,25)/E
    nu=F(1,50)
    results={}
    for rule,v,sgn in zip(tests,w_work,sign):
        assert all(sgn[i]==sgn[index[tuple(-x for x in k)]] for i,k in enumerate(modes))
        W=F(v,den**3)
        # Compare exactly with 0 and 1 using rational square inequalities.
        growth_positive=W>0 and W**2>nu**2*Q**2/amp2
        x2=Z**3/4;y2=nu**2*Q**2/amp2
        margin=W**2-x2-y2
        discriminant = margin**2 - 4*x2*y2
        exceeds = W>0 and margin>0 and discriminant>0
        below = W<=0 or margin<=0 or discriminant<0
        if rule == 'abs_x_ge_5':
            assert growth_positive and below
        ratio=2*(float(W)-float(nu*Q)/sqrt(float(amp2)))/float(Z)**1.5
        results[rule]={"W_raw":str(W),"positive":growth_positive,"G_over_1":exceeds,"G":ratio}
    split=[F(x,den**3) for x in by_count]
    assert split[3]==0 and sum(split)==F(results['original']['W_raw'])
    assert split[0]-split[1]+split[2]==F(results['abs_x_ge_5']['W_raw'])
    assert results['original']['G_over_1'] and not results['abs_x_ge_5']['G_over_1'] and results['abs_x_ge_5']['positive']
    results["selected_triad_audit"]={"signed_work_by_number_of_marked_modes":[str(x) for x in split],
            "one_marked_share_of_original_work":float(split[1]/sum(split))}
    return results

if __name__=="__main__":
    result=twins()
    for k,v in result.items():print(k,round(v['G'],6) if 'G' in v else v)
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2)+"\n")
