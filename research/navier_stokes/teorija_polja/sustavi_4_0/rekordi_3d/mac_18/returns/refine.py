"""Additional scalar resolution tests after a large tail or oversized recommended step."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip,json,sys,subprocess
import pandas as pd
from reference import changes

root=Path(sys.argv[1]).resolve()
def one(args):
    n,name,T=args
    stem=f'{name}{n}_dt01'
    dst=root/stem
    subprocess.run([root/'series',name,str(n),'.01',str(T),str(T),dst],check=True)
    a=pd.read_csv(str(dst)+'.csv',float_precision='round_trip')
    assert abs(a.t.iloc[-1]-T)<1.e-12
    with gzip.GzipFile(filename='data/'+stem+'.csv.gz',mode='wb',mtime=0) as fil:
        fil.write(a.to_csv(index=False,float_format='%.14g').encode())
    out=dict(name=name,n=n,T=T,dt=.01,events={k:changes(a.t,a[k]) for k in ['F1','Y1','Yp','Y']},
             end=[a.Y.iloc[-1],a.Yp.iloc[-1],a.F1.iloc[-1]],max_step_fraction=a.dt_fraction.max(),
             max_tail=a['tail'].max(),div=a['div'].max())
    print(out,flush=True)
    return out
# Same T. A late F1 sign switch for s24 seen only on 48^3 is under challenge.
with ThreadPoolExecutor(max_workers=4) as pool:
    res=list(pool.map(one,[(n,c,T) for n in (48,64) for c,T in [('s24',5.2),('tg',6)]]))
Path('refinement.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
