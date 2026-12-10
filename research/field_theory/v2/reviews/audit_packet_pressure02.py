"""Replay actual FULL-FEEDBACK06 NPZ archives and packet campaign final affine certificates.
Run in folder containing feedback48.zip, feedback64.zip, packet-core-{pair,margin,counter}.zip.
All summaries concern sampled trajectories, not continuum volume integrals."""
import numpy as np,zipfile,io,json,hashlib,glob,collections
from pathlib import Path
from fractions import Fraction as F
for p in glob.glob("packet-core-*.zip"):
    z=zipfile.ZipFile(p);assert z.testzip() is None
    r=json.loads(z.read('result.json'))
    for o in r['campaign']['obligations']:
        if 'checked_claim' not in o:
            print(o['id'],o['outcome']);continue
        c=o['checked_claim']['certificate']
        req=json.loads(z.read(next(n for n in z.namelist() if n.endswith('node_'+o['id']+'/request.json'))))
        rows=req['premises'];con=req['conclusion'];assert con['sense']=='<=' and F(con['b'])==0
        rows=rows+[{'a':{k:-F(v) for k,v in con['a'].items()},'b':-1,'sense':'<='}]
        if c['status']=='AFFINE_INCONSISTENT':
            weights=list(map(F,c['weights']));assert len(weights)==len(rows)
            s=collections.defaultdict(F);b=F(0)
            for a,w in zip(rows,weights):
                assert w>=0 or a['sense']=='='
                for k,v in a['a'].items():s[k]+=w*F(v)
                b+=w*F(a['b'])
            assert all(v==0 for v in s.values()) and b<0
        elif c['status']=='AFFINE_FEASIBLE_MODEL':
            pt={k:F(v) for k,v in c['point'].items()}
            for a in rows:
                val=sum(F(v)*pt[k] for k,v in a['a'].items());bb=F(a['b'])
                assert val==bb if a['sense']=='=' else val<=bb
        else: raise ValueError(c)
        print(o['id'],o['outcome'],'Fraction PASS')
out={}
for n in (48,64):
    p=Path(f'feedback{n}.zip');z=zipfile.ZipFile(p);assert z.testzip() is None
    trace=json.loads(z.read('trace.json'));times=np.array([v['t'] for v in trace]);data=[]
    for t in times:
        a=np.load(io.BytesIO(z.read(f'direct_{round(t*100):04d}.npz')))
        data.append({k:a[k] for k in ['W','rateparts','pressure','acc_parts','acc_total','D','G','Gfd']})
    W=np.array([a['W'] for a in data]);r=np.array([a['rateparts'].sum(axis=1) for a in data])
    P=np.array([a['pressure'] for a in data]);A=np.array([a['acc_total'] for a in data])
    D=np.array([a['D'] for a in data]);parts=np.array([a['acc_parts'] for a in data])
    assert np.max(abs(P-parts[:,:,0]))<1e-8
    k=int(np.ceil(.1*W.shape[1]));i0=np.argmin(abs(times-.8));cohort=np.argsort(W[i0],kind='stable')[-k:];rows=[]
    for i,t in enumerate(times):
        if t<.6-1e-9:continue
        top=np.argsort(W[i],kind='stable')[-k:];pos=r[i]>0;neg=P[i]<0;pneg=np.maximum(-P[i],0);posP=np.maximum(P[i],0)
        rows.append(dict(t=float(t),positive_P=float(np.mean(P[i]>0)),negative_P_given_growth=float(np.mean(neg[pos])) if pos.any() else None,positive_rate=float(np.mean(pos)),negative_acc_given_growth=float(np.mean((A[i]<0)[pos])) if pos.any() else None,top_share_W=float(W[i,top].sum()/W[i].sum()),top_share_D=float(D[i,top].sum()/D[i].sum()),top_share_negP=float(pneg[top].sum()/pneg.sum()) if pneg.sum() else None,top_share_posP=float(posP[top].sum()/posP.sum()) if posP.sum() else None,cohort_share_negP=float(pneg[cohort].sum()/pneg.sum()) if pneg.sum() else None,top_mean_P=float(P[i,top].mean()),cohort_mean_P=float(P[i,cohort].mean()),top_overlap=float(len(set(top)&set(cohort))/k),Pmean=float(P[i].mean()),Pabs=float(np.abs(P[i]).mean()),projection_abs=float(np.abs(parts[i,:,3]).mean()),Qtail=trace[i]['Qtail'],Grel=trace[i]['gradient_fd_relative']))
    sel=times>=.8-1e-9;t=times[sel];pa=np.trapezoid(P[sel],t,axis=0);aa=np.trapezoid(A[sel],t,axis=0);dr=r[-1]-r[i0]
    out[n]=dict(sha256=hashlib.sha256(p.read_bytes()).hexdigest(),cohort_size=k,rows=rows,cohort=dict(P=float(pa[cohort].mean()),A=float(aa[cohort].mean()),delta_rate=float(dr[cohort].mean()),rms_error=float(np.sqrt(np.mean((aa[cohort]-dr[cohort])**2))),all_P=float(pa.mean()),all_A=float(aa.mean()),all_delta_rate=float(dr.mean()),all_rms_error=float(np.sqrt(np.mean((aa-dr)**2))))
Path('pressure_cohort_audit.json').write_text(json.dumps(out,indent=2))
