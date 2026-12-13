"""Independent full RHS replay of angular MID-BAND12 on archived fields."""
from pathlib import Path
import hashlib,sys,json,math
import numpy as np
ROOT=Path(__file__).resolve().parent
source=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'source'
for line in (source/'SHA256SUMS').read_text().splitlines():
    sha,name=line.split(None,1)
    assert hashlib.sha256((source/name).read_bytes()).hexdigest()==sha,name
sys.path.insert(0,str(source))
from check import NS
kap=10/3
rows=[];ledgers=[];rhs=[]
for i in range(7):
    spec=json.loads((source/f'case{i}.json').read_text()); ns=NS(spec['n'],spec['nu']); nu=ns.nu
    with np.load(source/f'field{i}.npz') as ar:
        for state in ('initial','final'):
            a=ar[state]; w=(abs(a)**2).sum(0);r=ns.r;r2=ns.r2;D=float((r2*w).sum());N=ns.nonlinear(a);N2=ns.advective(a)
            rhs.append(float(np.linalg.norm(N-N2)))
            Scum=np.cumsum(np.bincount(r2.ravel(),weights=(r*np.sqrt(w)).ravel()))[r2]
            k_ad=spec['rows'][0 if state=='initial' else -1]['k']
            for k in (8.,12.,16.,k_ad):
                m=r**3/(r2+k*k);mass=m*w/2;L=float((2*k*k/(r2+k*k)*mass).sum());BH=float((r2*mass).sum());P=ns.work(a,N,m);P2=ns.work(a,N2,m)
                Q=min(k/2,3*(1+D/spec['D0'])**(1/3))
                cuts=sorted(set([0.,min(2.,k/2),Q,k/2,k,float(r.max()+1)]));vals={}
                for R in cuts:
                    v=a*(r<=R);vals[R]=(ns.work(v,ns.nonlinear(v),m),ns.work(v,ns.advective(v),m))
                for lo,hi in zip(cuts[:-1],cuts[1:]):
                    work=vals[hi][0]-vals[lo][0];other=vals[hi][1]-vals[lo][1];cap=float((kap*Scum*mass*((r>=lo/2)&(r<=hi))).sum())
                    assert abs(work)<=cap+2e-12,(i,state,k,lo,hi,work,cap)
                    rows.append(dict(i=i,state=state,k=k,lo=lo,hi=hi,work=work,cap=cap,defect=abs(work-other)))
                p_low=vals[Q][0];rem=P-p_low;remcap=float((kap*Scum*mass*(r>=Q/2)).sum())
                excess=float((np.maximum(kap*Scum-nu*r2,0)*mass*(r>=Q/2)).sum());old_excess=float((np.maximum(5*Scum-nu*r2,0)*mass*(r>=Q/2)).sum())
                assert abs(rem)<=remcap+2e-12
                assert P-nu*BH<=p_low+excess+2e-12
                assert excess<=old_excess+2e-12
                ledgers.append(dict(i=i,state=state,k=k,Q=Q,L=L,BH=BH,P=P,P_low=p_low,P_rem=rem,excess=excess,old_excess=old_excess,defect=abs(P-P2)))
valid=[a for a in rows if a['cap']>1e-14];active=[a for a in rows if abs(a['work'])>1e-12];red=[1-a['excess']/a['old_excess'] for a in ledgers if a['old_excess']>1e-14]
summary=dict(fields=14,band_cases=len(rows),ledger_cases=len(ledgers),nonzero_bands=len(active),max_actual_cap=max(abs(x['work'])/x['cap'] for x in valid),max_rhs_defect=max(rhs),max_band_defect=max(x['defect'] for x in rows),max_full_defect=max(x['defect'] for x in ledgers),mean_excess_reduction=float(np.mean(red)),min_excess_reduction=min(red),max_excess_reduction=max(red),zero_excess=sum(x['excess']<1e-12 for x in ledgers),low_clock_C=5*kap/(8*math.sqrt(6)*math.pi),h_over_nu2=4*math.pi**2/(33*kap*kap))
(ROOT/'replay.json').write_text(json.dumps({'summary':summary,'bands':rows,'ledgers':ledgers},indent=2));print(json.dumps(summary,indent=2))
