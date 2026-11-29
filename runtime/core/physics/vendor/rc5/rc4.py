"""RC4: exact interval optimizer on a discrete spectral grid + held-out stress test."""
import numpy as np, json, csv, time
from pathlib import Path
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
from rc2_reference import anchors,trans
OUT=Path(__file__).parent
TA=308.15; T=278.15; ANG=np.arange(20,91,5); H=.2; SOLAR=2.
# Grid search over angle and number of bands; interval placements inferred by DP.
def model(step=.1,nang=48):
    l=np.arange(3+step/2,50,step); lm=l*1e-6
    z,w=leggauss(nang); z=(z+1)/2; w=w/2
    def M(t):return 2*np.pi*6.62607015e-34*299792458**2/lm**5/np.expm1(.014387768775/(lm*t))*1e-6*step
    amb=M(TA)
    def contrib(t,angle,sky):
        depth,shift,h,solar,tw,aw,rw,stray=sky
        tz=np.interp(l+shift,anchors,trans)
        lo=np.cos(np.deg2rad(angle)); mu=lo+(1-lo)*z; wt=w*(1-lo)*2*mu
        st=(tz[:,None]**(depth/mu[None,:]))@wt*(1-stray)
        base=(tw+aw)*(M(t)-amb)*(1-lo**2)+tw*amb*st
        elo=.03/(1-.97*rw); ehi=.95/(1-.05*rw)
        return elo*base.sum()-h*(TA-t)-solar,(ehi-elo)*base
    def power(t,design,sky):
        angle,bands=design; b,v=contrib(t,angle,sky)
        mask=np.zeros(len(l),bool)
        for a,c in bands:mask|=(l>=a)&(l<c)
        return float(b+v[mask].sum())
    return l,contrib,power
# Maximum sum of <=K disjoint intervals, each >=m bins, gap >=1 bin.
# dp[j,i]: optimum with exactly j intervals in first i bins; prefix maximum yields O(K*N).
def intervals(v,K,m):
    n=len(v); s=np.r_[0.,np.cumsum(v)]; dp=np.full((K+1,n+1),-np.inf); dp[0]=0
    start=np.full((K+1,n+1),-1,int)
    for j in range(1,K+1):
        best=-np.inf; arg=-1
        for i in range(1,n+1):
            a=i-m
            if a>=0:
                x=dp[j-1,max(0,a-1)]-s[a]
                if x>best:best=x;arg=a
            if best+s[i]>dp[j,i-1]:dp[j,i]=best+s[i];start[j,i]=arg
            else:dp[j,i]=dp[j,i-1]
    ret=[]
    for j in range(K+1):
        k=j;i=n;bands=[]
        while k and i>0:
            a=start[k,i]
            if a<0:i-=1;continue
            bands.append((a,i));i=max(0,a-1);k-=1
        ret.append((float(dp[j,n]),bands[::-1]))
    return ret
# brute-force audit of DP, using small arrays and independent enumeration of masks.
def audit():
    rng=np.random.default_rng(771); checks=0
    for _ in range(25):
        v=rng.integers(-5,6,10); m=2; K=3
        ans=intervals(v,K,m); truth=[-np.inf]*(K+1)
        for bits in range(1<<len(v)):
            mask=np.array([(bits>>i)&1 for i in range(len(v))],bool)
            d=np.diff(np.r_[False,mask,False].astype(int)); a=np.where(d==1)[0]; b=np.where(d==-1)[0]
            if len(a)<=K and np.all(b-a>=m):truth[len(a)]=max(truth[len(a)],v[mask].sum())
        for (got,_),ref in zip(ans,truth): assert got==ref,(got,ref);checks+=1
    return checks

def sky(depth,shift=0,h=H,solar=SOLAR,tw=.9,aw=.05,rw=.05,stray=.02):return (depth,shift,h,solar,tw,aw,rw,stray)

def main():
    start=time.perf_counter();checks=audit(); l,contrib,power=model(); _,_,fine=model(.025,96)
    # Three distinct objectives. Worst case over ordered training profiles is exactly wet due to monotonicity.
    train=[sky(.5),sky(1),sky(2)]
    strategies={'mean':np.array([1/3]*3),'moderate':np.array([0,1,0]),'worst':np.array([0,0,1])}
    rows=[]; memory=[]; selected={}
    for name,weights in strategies.items():
        bests={}
        for angle in ANG:
            arr=[contrib(T,angle,s) for s in train]; base=float(weights@np.array([a[0] for a in arr])); v=weights@np.array([a[1] for a in arr]); upper=base+np.maximum(v,0).sum()
            for k,(score,idx) in enumerate(intervals(v,5,4)):
                bands=[(round(3+.1*a,6),round(3+.1*b,6)) for a,b in idx]; design=(int(angle),bands)
                result=dict(strategy=name,k=k,angle=int(angle),bands=bands,score=float(base+score),relaxed_upper=float(upper))
                rows.append(result)
                if k not in bests or result['score']>bests[k]['score']:bests[k]=result
        # use extra bands only if improvement over simpler design exceeds .25 W/m2
        chosen=bests[0]
        for k in range(1,6):
            item=bests[k]; gain=item['score']-chosen['score']
            accept=gain>.25
            memory.append(dict(strategy=name,k=k,gain_W_m2=gain,accepted=accept,reason='gain_above_complexity_threshold' if accept else 'insufficient_gain'))
            if accept:chosen=item
        selected[name]=(chosen['angle'],chosen['bands'])
    # Freeze candidates before evaluation. Different seed and perturbed atmospheric spectrum and parasitics.
    designs={'RC3_moderate':(70,[(8,12.5),(20,22)]),'RC3_wet':(60,[(10,12.5)]),'standard':(90,[(8,13)]),**{'RC4_'+k:v for k,v in selected.items()}}
    rng=np.random.default_rng(20261126); hold=[]
    for i in range(120):
        dep=rng.uniform(.5,2.4); shift=rng.uniform(-.20,.20); h=rng.uniform(.15,.45); sol=rng.uniform(1,4); tw=rng.uniform(.84,.92); aw=(1-tw)*.5; rw=aw; stray=rng.uniform(.01,.05)
        s=sky(dep,shift,h,sol,tw,aw,rw,stray)
        for name,d in designs.items():hold.append(dict(case=i,design=name,depth=dep,shift=shift,h=h,solar=sol,tw=tw,aw=aw,rw=rw,stray=stray,P5=fine(T,d,s),P10=fine(T+5,d,s)))
    summaries={}
    for name,d in designs.items():
        vals=np.array([r['P5'] for r in hold if r['design']==name]); v10=np.array([r['P10'] for r in hold if r['design']==name]);
        trainp=[fine(T,d,s) for s in train]; eq=[brentq(lambda t:fine(t,d,s),120,400)-273.15 for s in train]
        summaries[name]=dict(angle=d[0],bands=d[1],trainP5=trainp,trainTeq_C=eq,meanP5=float(vals.mean()),p10P5=float(np.quantile(vals,.1)),minP5=float(vals.min()),positive5=int((vals>0).sum()),positive10=int((v10>0).sum()),meanP10=float(v10.mean()),refine_max=max(abs(fine(T,d,s)-power(T,d,s)) for s in train))
    # Compare against RC3 on the same scenarios, no retuning.
    for name in ['RC4_mean','RC4_moderate','RC4_worst']:
        x=np.array([r['P5'] for r in hold if r['design']==name]); y=np.array([r['P5'] for r in hold if r['design']=='RC3_wet']); summaries[name]['wins_vs_RC3_wet']=int((x>y).sum())
    res=dict(dp_bruteforce_checks=checks,search_rows=len(rows),spectral_bins=len(l),holdout_scenarios=120,holdout_evaluations=len(hold),strategies=summaries,elapsed_s=time.perf_counter()-start)
    for filename, data in [('search.json',rows),('memory.json',memory),('results.json',res)]: (OUT/filename).write_text(json.dumps(data,indent=2,allow_nan=False))
    with (OUT/'holdout.csv').open('w') as f:w=csv.DictWriter(f,fieldnames=hold[0]);w.writeheader();w.writerows(hold)
    print(json.dumps(res,indent=2))
if __name__=='__main__':main()
