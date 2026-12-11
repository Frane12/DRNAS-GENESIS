"""Recompute FT29 metrics independently from archived traces, not a new simulation."""
import csv, json, zipfile, io, hashlib, sys
from pathlib import Path
import numpy as np
FILES={'tg24':16507448405,'tg32':16508390194,'tg32fine':16507538550,'tg48':16508385338,'random24':16508355390,'random32':16508235717,'shear':16506628628}
def audit(root):
    report={}; traces={}
    for key,ident in FILES.items():
        path=root/f'github-actions-artifact-{ident}.zip'
        with zipfile.ZipFile(path) as z:
            assert z.testzip() is None
            summary=json.loads(z.read('summary.json'))
            rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(z.read('trace.csv').decode()))]
            predictions=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(io.StringIO(z.read('forecast.csv').decode()))]
        lookup={(int(r['id']),round(r['t']*20)):r for r in rows}; assert len(lookup)==len(rows)==summary['valid_rows']
        assert min(r['q'] for r in rows)>=.2-1e-14
        traces[key]=lookup
        errors=[]; reconstructed=[]; events=[]
        for (j,i),r in lookup.items():
            b=lookup.get((j,i+1))
            if b and r['beta']*b['beta']<0: events.append((j,i,1 if r['beta']>0 else -1))
            errors.append(abs(r['N']+r['P']+r['nuM']-r['derivative']-r['closure']))
            for lag in (2,4):
                path=[lookup.get((j,k)) for k in range(i,i+lag+1)]
                if any(x is None for x in path):continue
                h=lag/20; b=path[-1]; base=r['beta']; p=base+h*(r['N']+r['P']+r['nuM'])
                reconstructed.append(dict(id=j,t=r['t'],h=h,actual=b['beta'],baseline=base,pde=p,direct=base+h*r['derivative'],crossing_pred=int(base*p<0),crossing_observed=int(any(x['beta']*y['beta']<0 for x,y in zip(path,path[1:]))),no_pressure=p-h*r['P'],no_visc=p-h*r['nuM'],no_N=p-h*r['N']))
        assert len(events)==len(summary['events']) and len(reconstructed)==len(predictions)
        reported={(int(r['id']),round(r['t']*20),round(r['h']*20)):r for r in predictions}
        err=max(abs(r[k]-reported[(int(r['id']),round(r['t']*20),round(r['h']*20))][k]) for r in reconstructed for k in r)
        assert err<1e-10 and max(errors)<1e-10
        def metrics(rr):
            if not rr:return None
            out={k+'_mae':float(np.mean([abs(r[k]-r['actual']) for r in rr])) for k in ('baseline','pde','direct','no_pressure','no_visc','no_N')}
            out.update(count=len(rr),**{name:sum(r['crossing_pred']==a and r['crossing_observed']==b for r in rr) for name,a,b in [('tp',1,1),('fp',1,0),('fn',0,1),('tn',0,0)]})
            return out
        for h in (.1,.2):
            m=metrics([r for r in reconstructed if abs(r['h']-h)<1e-12]); assert all(abs(m[k]-summary['metrics'][str(h)][k])<1e-10 for k in m)
        report[key]=dict(artifact=ident,sha256=hashlib.sha256((root/f'github-actions-artifact-{ident}.zip').read_bytes()).hexdigest(),rows=len(rows),events=len(events),forecast_count=len(reconstructed),forecast_reconstruction_max=err,closure_reconstruction_max=max(errors),metrics=summary['metrics'],early_h01=metrics([r for r in reconstructed if abs(r['h']-.1)<1e-12 and r['t']+.1<=.5+1e-12]),late_h01=metrics([r for r in reconstructed if abs(r['h']-.1)<1e-12 and r['t']>=1.5]),max_tail=summary['max_tail'],max_closure=summary['max_closure'],max_beta_defect=summary['max_beta_defect'],max_c_defect=summary['max_c_defect'])
    compare={}
    for a,b in [('tg24','tg32'),('tg32','tg32fine'),('tg32','tg48'),('random24','random32')]:
        common=traces[a].keys() & traces[b].keys(); dif=np.array([traces[a][i]['beta']-traces[b][i]['beta'] for i in common]);compare[a+'_'+b]={'common':len(common),'mean_abs_beta_difference':float(np.mean(abs(dif))),'max_abs_beta_difference':float(np.max(abs(dif))),'sign_mismatch':int(sum(traces[a][i]['beta']*traces[b][i]['beta']<0 for i in common))}
    return {'records':report,'comparisons':compare,'totals':{k:sum(r[k] for r in report.values()) for k in ('rows','events','forecast_count')},'scope':'reconstruction from sampled finite-mode paths; repeated grids and overlapping windows not independent'}
if __name__=='__main__':print(json.dumps(audit(Path(sys.argv[1])),indent=2))
