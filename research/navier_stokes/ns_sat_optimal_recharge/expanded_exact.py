
"""Exact full-output check of gradient-assisted expanded candidate set."""
from optimal_recharge import *
CANDIDATES = [{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1]],"x":[1,0,0,0,1,0,0,0,-362497,-351958,10000000,9997318,1,0,0,0,1,0,0,0,2014949,2153,3503173,-474,1060914,1449,2001310,259,473764,551,1084982,-280]},{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1],[-3,-2,-2],[4,2,2],[-4,-1,-1],[-2,0,0]],"x":[1,0,0,0,1,0,0,0,-367554,-367555,10000000,9995881,1,0,0,0,1,0,0,0,2008157,402,3516201,766,1003026,565,1905939,1105,583478,-94,1211083,-179,-103489,25,64581,-17,-22321,36,-16016,23,62,8,-2099,-21,-2998,1497,-90027,44964]},{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1],[-3,-2,-2],[4,2,2],[-4,-1,-1],[-2,0,0],[-5,-3,-3],[5,2,2],[-6,-3,-3],[-3,0,0]],"x":[1,0,0,0,1,0,0,0,-367290,-367285,10000000,9996442,1,0,0,0,1,0,0,0,2008554,349,3516091,662,1002416,485,1905136,950,582643,-86,1211222,-166,-104659,20,65496,-13,-23351,31,-16916,20,-414,1,24,-1,-3186,1592,-90894,45410,-6634,1,380,0,-6292,2,-5589,1,56,1,-22,0,-123,41,-1013,338]},{"ks":[[1,0,1],[0,1,0],[1,0,0],[1,1,0],[2,0,1],[1,1,1],[2,1,1],[3,1,1],[-3,-2,-2],[4,2,2],[-4,-1,-1],[-2,0,0],[-5,-3,-3],[5,2,2],[-6,-3,-3],[-3,0,0],[7,4,4],[7,3,3],[8,4,4],[-5,-1,-1],[2,-1,-1],[-9,-4,-4],[0,-1,-1],[1,-1,-1],[-8,-3,-3],[6,2,2],[-9,-5,-5],[-4,-3,-3],[2,2,2],[-6,-1,-1],[0,2,2],[6,4,4]],"x":[1,0,0,0,1,0,0,0,-367261,-367256,10000000,9996540,1,0,0,0,1,0,0,0,2008604,339,3516108,643,1002392,470,1905099,923,582577,-85,1211342,-162,-104616,19,65437,-13,-23377,30,-16952,19,-364,1,44,-1,-3204,1602,-90921,45423,-6654,1,378,0,-6250,2,-5589,1,32,1,-14,0,-114,38,-984,329,169,0,-81,0,-196,0,-22,0,-20,0,9,0,40,0,-110,0,-26,0,68,1,105,0,42,0,5,1,-28,1,4,1,-5,-1,28,0,9,0,40,0,-17,0,5,0,6,0,-5,0,-8,0,50,1,14,0,1,0,85,0,-79,0,-37,0,0,0,-3,0]}]
THRESHOLDS_ADV = [Q('0.85'),Q('0.75'),Q('0.5'),Q('0.25'),Q('0.1'),Q('0.01'),Q(0)]
def expanded():
    rows=[]; certs=[]
    for idx,case in enumerate(CANDIDATES):
        d=exact(case['ks'],case['x']); inf,att,v=optimum(d)
        # H/P margin at least 0.1%, not just boundary limit.
        nu=min(v,Q(999,1000)*d['P']/d['A']); loss=delta(d,nu);H=d['P']-nu*d['A'];assert H>0
        assert H==d['B']/(4*nu)-nu*d['Z']**2/d['U']-loss*d['B']/(4*nu)
        row={'id':idx,'n':len(case['ks']),'stats':d,'inf':inf,'attained':att,'delta':loss,'nu':nu,'H':H,'H_over_P':H/d['P'],'delta_float':float(loss),'H_over_P_float':float(H/d['P']),'inf_float':float(inf),'output_fraction':float(d['B_out']/d['B'])}
        rows.append(row)
    for eps in THRESHOLDS_ADV:
        valid=[]
        for row in rows:
            w=witness(row['stats'],eps)
            if w is not None: valid.append(dict(id=row['id'],**w))
        ids={v['id'] for v in valid}; cnf=[clause(i,2) for i in range(4) if i not in ids]
        for i in range(4):
            sat=all(any(bool(i>>(abs(l)-1)&1)==(l>0) for l in c) for c in cnf)
            assert sat==(i in ids)
        proof=[]
        if not valid:proof=rup_proof(2);check_rup(cnf,proof)
        certs.append(dict(eps=eps,verdict='SAT' if valid else 'UNSAT',valid_count=len(valid),best=min(valid,key=lambda w:w['delta']) if valid else None,cnf='p cnf 2 %s\n'%len(cnf)+'\n'.join(' '.join(map(str,c))+' 0' for c in cnf)+'\n',rup='\n'.join(' '.join(map(str,c))+' 0' for c in proof)+'\n' if proof else None))
    return dict(cases=rows,certificates=certs,scope='Four adversarial rational fields: 8/12/16/32 positive representatives, all positive real viscosities with strict H>0, no continuum over fields')
if __name__=='__main__':print(json.dumps(expanded(),default=str,separators=(',',':')))
