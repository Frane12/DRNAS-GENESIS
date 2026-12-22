"""UNIFIED26: exact finite controls; this is not a continuum certificate."""
import argparse,json,sys,tempfile
from pathlib import Path
import sympy as sp

def run(root,output):
    sys.path.insert(0,str(root))
    from common import nhc
    import genesis,nemesis
    from finite import query
    nu=sp.symbols('nu',positive=True)
    rows=[dict(Wprime=1,W4=1,I=-3,H=nu),dict(I=1,Turn=-1,Pressure=1)]
    sr=[{(k,0,0):v for k,v in row.items()} for row in rows]
    e=genesis.Engine(sr,['Wprime','W4','H','Turn','Pressure'],axes=(),max_order=0,budget=1000)
    rel,_=e.discover();assert rel and genesis.verify(sr,rel)
    coef=rel.row[('Wprime',0,0)]
    assert {k[0]:sp.cancel(x/coef) for k,x in rel.row.items()}==dict(Wprime=1,W4=1,H=nu,Turn=-3,Pressure=3)
    nn=[]
    for sign in (1,-1):
        task=dict(kind='nonnegative',n=2,box=[['0','1'],['0','1']],
                  polynomial=[[str(7*sign),[2,0]],[str(-6*sign),[0,2]]])
        cert,_,_=nemesis.challenge('reasoning',task,budget=64,seconds=1)
        assert cert and cert['status']=='CERTIFIED_COUNTEREXAMPLE'
        control=nhc.assess('reasoning',task,[cert],seconds=4)
        assert control['status']=='PASS'
        nn.append(dict(polarity=sign,witness=cert['proof']['point'],nhc=control['status']))
    # Scaled exact local jets in different spatial directions; zero and both signs.
    pair=[(i,j) for i in range(3) for j in range(3)]
    p=[7*i*i-6*j*j>0 for i,j in pair];n=[7*i*i-6*j*j<0 for i,j in pair];yes=[True]*len(pair)
    outs=[]
    for name,l,r in [('positive_visc',p,yes),('negative_visc',n,yes),('both_strict_signs',p,n)]:
        o=query(output,name,l,r,name);outs.append(dict(name=name,CORE=o['core']['status'],NS_SAT=o['DRNAS_SAT'],
          selected=o['selected'],jet=pair[o['selected']] if o['selected'] is not None else None,
          cnf_sha256=o['cnf_sha256'],cert_sha256=o['cert_sha256']))
    assert [o['CORE'] for o in outs]==['SAT','SAT','UNSAT']
    return dict(SCOPE='EXACT_IDENTITIES_AND_FINITE_LOCAL_JET_CATALOG_ONLY',GENESIS='reconstructed Wprime+W4−3Turn+3Pressure+nu*H=0',NEMESIS_NHC=nn,CORE_NS_SAT=outs)
def main():
    p=argparse.ArgumentParser();p.add_argument('engine_dir',type=Path);p.add_argument('--out',type=Path)
    a=p.parse_args()
    if a.out:
        a.out.mkdir(parents=True,exist_ok=True)
        o=run(a.engine_dir,a.out)
    else:
        with tempfile.TemporaryDirectory() as td:o=run(a.engine_dir,Path(td))
    print(json.dumps(o,indent=2))
if __name__=='__main__':main()
