
"""Exact quadratic production-brake table; all fields on T^3, full generated modes."""
from optimal_recharge import *
from quadratic_jet import jet
FIELDS=[{"ks":[[1,1,0],[2,0,1],[3,1,1]],"x":[-1000,-1000,-1000,-4000,-1000,0,-1000,-1000,-4000,-1000,2000,0]},{"ks":[[1,0,0],[0,1,0],[1,1,0],[0,0,1],[1,0,1],[1,1,1]],"x":[0,-1000,-3000,-1000,1000,-2000,-1000,-2000,2000,-2000,-4000,-4000,-2000,-1000,-3000,2000,1000,-2000,-1000,-4000,3000,1000,1000,3000]},{"ks":[[1,0,0],[0,1,1],[1,1,1]],"x":[-1000,4000,2000,0,3000,0,-3000,-2000,3000,3000,0,-2000]},{"ks":[[1,1,0],[2,0,1],[3,1,1]],"x":[0,-3000,1000,-3000,0,1000,0,-4000,-1000,-2000,-1000,-3000]}]
FACTORS=[Q(1,10000),Q(1,100),Q(1,2),Q(11,10)]
THRESHOLDS=[Q(0),Q(1),Q(10),Q(100),Q(1000),Q(10000),Q(100000)]
def panel_q():
    rows=[]; certs=[]
    for f,fielddata in enumerate(FIELDS):
        s=exact(**fielddata)
        assert s['P']>0
        for g,fac in enumerate(FACTORS):
            nu=fac*s['P']/s['A']; d=jet(**fielddata,nu=nu)
            rows.append(dict(id=4*f+g,field=f,nu_factor=fac,**d))
    for thresh in THRESHOLDS:
        valid=[r['id'] for r in rows if r['strict'] and r['Q']>=thresh]
        cnf=[clause(i,4) for i in range(16) if i not in set(valid)]
        for idx in range(16):
            sat=all(any(bool(idx>>(abs(l)-1)&1)==(l>0) for l in c) for c in cnf)
            assert sat==(idx in valid)
        proof=[]
        if not valid:proof=rup_proof(4);check_rup(cnf,proof)
        certs.append(dict(Q_threshold=thresh,verdict='SAT' if valid else 'UNSAT',valid=valid,cnf='p cnf 4 %s\n'%len(cnf)+'\n'.join(' '.join(map(str,c))+' 0' for c in cnf)+'\n' if cnf else 'p cnf 4 0\n',rup='\n'.join(' '.join(map(str,c))+' 0' for c in proof)+'\n' if proof else None))
    return dict(cases=rows,certificates=certs,scope='16 exact field-viscosity pairs selected after exploratory search, not blind or continuum')
if __name__=='__main__':print(json.dumps(panel_q(),default=str,separators=(',',':')))
