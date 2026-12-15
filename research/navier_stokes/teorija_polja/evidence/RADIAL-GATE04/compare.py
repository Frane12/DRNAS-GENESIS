"""Paired diagnostic on nine immutable NS09 states, not a DNS trajectory.
Run after replay.py; require equal optimizing K for each pair before comparing P_rho.
"""
import json,sys
from pathlib import Path

def main():
    p=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('replay.json')
    d=json.loads(p.read_text()); rows=d['rows']
    idx={(r['tag'],r['t'],r['m']):r for r in rows}
    assert len(rows)==len(idx)==36
    base=[r for r in rows if r['tag']=='96-80']
    assert len(base)==12
    result={"scope":"paired sampled periodic diagnostics only; not error bounds, convergence proof or R3 certificate", "n_rows":36,"max_ratio":d['max_ratio'],"max_balance_defect":d['max_balance_defect'],"max_operator_defect":d['max_operator_defect'],"positive_rows":sum(r['P_rho']>0 for r in rows),"negative_rows":sum(r['P_rho']<0 for r in rows),"pairs":{},"global_R3":"OPEN"}
    for tag in ('96-160','128-80'):
        pairs=[(x,idx[tag,x['t'],x['m']]) for x in base]
        assert all(x['K']==y['K'] for x,y in pairs), 'different optimizing K; cannot compare signed work at different K'
        stats={}
        for k in ('all_cap','dyadic_cap','P_rho','all_over_dyadic'):
            vals=[(abs(x[k]-y[k])/abs(x[k]),x['t'],x['m'],x['K']) for x,y in pairs if x[k]!=0]
            v,t,m,K=max(vals)
            stats[k]=dict(max_relative_difference=v,t=t,m=m,K=K)
        result['pairs'][tag]=dict(matched=12,sign_agreement=sum(x['P_rho']*y['P_rho']>0 for x,y in pairs),stats=stats)
    p.with_name('paired.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print('RADIAL_GATE_PAIRED',json.dumps(result,allow_nan=False))
if __name__=='__main__':main()
