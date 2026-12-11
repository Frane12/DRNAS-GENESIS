"""Rebuild complete periodic residual envelopes from pinned GND11 polynomials.

The native scalar checker checks these envelopes conditionally. This adapter
retains all convolution output modes; it is not an interval DNS solver.
"""
from pathlib import Path
import hashlib,json,sys
from fractions import Fraction as Q
import gnd11_reference as g
ROOT=Path(__file__).resolve().parents[5]
PIN='9564b9d0b2c9e07799aa9d776b36d9e8b7b44d3279195b6ab0fdd987ac6c46e7'


def convert(result):
    nu=Q(result['nu']);h=Q(result['h']);segments=[]
    for reference in result['reference']:
        aa=[{tuple(map(int,k.split(','))):tuple(v) for k,v in a.items()} for a in reference]
        fields=[g.physical(a) for a in aa]
        def B(i,j):return g.projected(g.conv(fields[i],fields[j]))
        def D(i):return {k:g.mul(-nu*g.dot(k,k),v) for k,v in fields[i].items()}
        m=[g.norm(a,0) for a in fields]
        m2=[sum(m[i]*m[j] for i in range(3) for j in range(3) if i+j==k) for k in range(5)]
        residual=[]
        for k in range(5):
            terms=[g.sc(-1,B(i,k-i)) for i in range(max(0,k-2),min(k,2)+1)]
            if k<2:terms.append(g.sc(Q(k+1)/h,fields[k+1]))
            if k<=2:terms.append(g.sc(-1,D(k)))
            residual.append(g.sumfields(*terms))
        # All residual modes, including modes outside the reference support.
        segments.append(dict(duration=str(h),m2=list(map(str,m2)),
                             f=[str(g.norm(a,-1)) for a in residual],
                             g1=[str(g.norm(a,1)) for a in fields],jump='0'))
    return {'kind':'ns_residual','viscosity':str(nu),'initial_error':'0','segments':segments,
            'source':{'id':f"GND11-CRITICAL geometry={result['geometry']} amp={result['amp']} h={h}",
                      'sha256':hashlib.sha256(json.dumps(result['reference'],sort_keys=True).encode()).hexdigest(),
                      'domain':'T3','norms':'full_chi_euclidean'},'max_halvings':10}


def main():
    code=Path(g.__file__)
    if hashlib.sha256(code.read_bytes()).hexdigest()!=PIN:raise ValueError('Pinned reference generator changed')
    out=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent
    out.mkdir(parents=True,exist_ok=True)
    cases=[(Q(1,20),Q(1,20),Q(1,20),4,1),(Q(1,50),Q(1,20),Q(1,40),8,1),
           (Q(1,20),Q(1,20),Q(1,40),8,1),(Q(1,50),Q(1,5),Q(1,20),4,1),
           (Q(1,20),Q(1,20),Q(1,40),8,2)]
    tasks=[];baseline=[]
    for i,c in enumerate(cases,1):
        r=g.run(*c);tasks.append(convert(r))
        (out/f'reference_{i}.json').write_text(json.dumps(r,indent=2))
        baseline.append({'case':i,'pass':r['pass_all'],'endpoint_candidate':r['rows'][-1]['X_exact'],
                         'max_residual_wave':max(x['max_res_k'] for x in r['rows'])})
    proposal={'schema_version':'1.0','action':'execute','user_message':'Nastavi kritičnu rezidualnu provjeru teorije fluida.',
              'summary':'Puni periodički reziduali GND11 kroz novu adaptivnu kritičnu rutu.',
              'assumptions':['Norme generirane punom racionalnom konvolucijom; analitički PDE prijenos zahtijeva zasebnu recenziju.',
                             'Torus nije R3; neuspjela ograda nije singularnost.'],
              'task':{'kind':'portfolio','tasks':tasks,'per_task_seconds':30}}
    (out/'frontier.json').write_text(json.dumps(proposal,indent=2)+'\n')
    (out/'baseline.json').write_text(json.dumps(baseline,indent=2)+'\n')
    print(json.dumps(baseline))
if __name__=='__main__':main()
