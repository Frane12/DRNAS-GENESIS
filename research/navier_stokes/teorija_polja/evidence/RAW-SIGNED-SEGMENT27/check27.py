"""SEGMENT27: frozen WINDOW25/SEGMENT26 T3 panel, rational modal boxes,
convex integrating factor, and local weighted contrast tube.
No R3 or uniform-donor inference. Ramp is diagnostic.
"""
from pathlib import Path
import sys, json, hashlib
from collections import defaultdict
HERE=Path(__file__).resolve().parent
P=HERE.parent
sys.path.insert(0,str(P/'RAW-SIGNED-SEGMENT26'))
import check26 as prev
from check26 import F, D, up, down, rt, expup, q2, dot, weight, initial, conv, picard, mul, verify, coeffnorms, sigint, weightedpair, addsc, bounds, c, rho, d, threshold, product, median

def group_modes(field):
    out=defaultdict(list)
    for (sig,q),v in field.items(): out[q].append((sig,v))
    return out

def modal_boxes(groups,iv):
    # Every actual component lies in its signed interval. Opposite
    # temporal signatures may cancel within a Fourier mode.
    out={}
    for q,terms in groups.items():
        mag2=F(0)
        for k in range(3):
            lo=hi=F(0)
            for s,v in terms:
                x=v[k]; l,h=iv[s]
                if x>=0: lo+=x*l; hi+=x*h
                else: lo+=x*h; hi+=x*l
            mag2+=max(abs(lo),abs(hi))**2
        out[q]=rt(mag2)
    return out

def phi(G):
    # Integral_0^1 exp(G*s) ds <= (1+exp(G))/2 by convexity.
    return up((1+expup(G))/2)

def trial(prm,old,base,M):
    geo,A,h,K,nu=prm
    T=1/(nu*K*K)
    a=initial(geo,A,h,K); n=conv(a,a); b=picard(a,n)
    v={**a,**b}; assert len(v)==len(a)+len(b)
    f={key:mul(-1,x) for key,x in conv(v,v).items() if key[0][1]}
    verify(f)
    cs=[coeffnorms(f,0),coeffnorms(f,1),coeffnorms(v,1,True),coeffnorms(v,2,True)]
    fm,vm=group_modes(f),group_modes(v)
    lam=d*nu*K*K
    pairs=[]
    for soft in (False,True):
        Z={s:x/2 for s,x in weightedpair(v,v,K,soft).items()}
        P0=addsc(weightedpair(v,v,K,soft,lambda q:lam/2-nu*q2(q)),weightedpair(v,n,K,soft))
        pairs.append((Z,P0))
    sigs=set().union(*(set(x) for x in cs),*(set(x) for pair in pairs for x in pair))
    e0=e1=F(0)
    action=[F(0),F(0)]; delta=[F(0),F(0)]
    positive=[0,0]
    for j in range(M):
        l,r=T*j/M,T*(j+1)/M; dt=r-l
        iv={s:sigint(s,nu,l,r) for s in sigs}
        fa,va=modal_boxes(fm,iv),modal_boxes(vm,iv)
        # Both routes enclose the same pointwise norms. Take their minimum.
        box=[rt(sum(x*x for x in fa.values())),
             rt(sum(q2(q)*x*x for q,x in fa.items())),
             sum(rt(q2(q))*x for q,x in va.items()),
             sum(q2(q)*x for q,x in va.items())]
        I0,I1,G,H=[up(dt*min(x,sum(y*iv[s][1] for s,y in co.items()))) for x,co in zip(box,cs)]
        e0=up(e0*expup(G)+I0*phi(G))
        e1=up(e1*expup(2*G)+(I1+H*e0)*phi(2*G))
        for z,soft in enumerate((False,True)):
            Z,P0=pairs[z]
            zu=bounds(Z,iv)[1]; pu=bounds(P0,iv)[1]
            if zu>0 and pu>0:
                action[z]+=dt*pu;positive[z]+=1
            # e0/e1 bound the whole cell on a smooth bootstrap prefix.
            # Older global bounds can cap the local majorants.
            E0=min(e0,F(base[z]['E0'])); E1=min(e1,F(base[z]['E1']))
            BU=rt(sum(weight(q,K,soft)[0]*x*x for q,x in va.items()))
            VU=rt(sum(abs(weight(q,K,soft)[1])*x*x for q,x in va.items()))
            CU=1 if soft else 4
            EU=min(E0,rt(CU)*E1/K)
            HA=min(rt(c)*EU,rt(max(c/4,rho*CU))*E1/K)
            dd=min(c*(BU*EU+EU*EU/2),VU*HA+HA*HA/2)
            delta[z]=max(delta[z],dd)
    rows=[]
    for z,soft in enumerate((False,True)):
        o,bb=old[z],base[z]
        B0=F(o['B0']); assert B0>0
        E0=min(e0,F(bb['E0'])); E1=min(e1,F(bb['E1']))
        boot=8*E1<nu
        Av=min(up(action[z]/B0),F(bb['signed_Av']),F(o['Av']))
        S=min(up(Av+2*delta[z]/B0),F(bb['S']))
        rows.append(dict(geo=geo,A=str(A),h=str(h),K=K,nu=str(nu),soft=soft,M=M,
           E0=str(E0),E1=str(E1),S=str(S),Av=str(Av),delta=str(delta[z]),boot=boot,
           passed=boot and S<threshold,positive_cells=positive[z],
           old_boot=bb['boot'],old_pass=bb['passed'],
           old_E1=bb['E1'],old_S=bb['S']))
    return rows

def key(r):return (r['geo'],F(r['A']),F(r['h']),r['K'],F(r['nu']),r['soft'])
def main():
    q=P/'RAW-NONRESONANT-WINDOW25'/'results25.json'
    w=P/'RAW-SIGNED-SEGMENT26'/'results26_32.json'
    assert hashlib.sha256(q.read_bytes()).hexdigest()=='26ce6f827f410d6750b9df0fc3a80e9fe09ec51376aaacba911bdfacb03c20c9'
    assert hashlib.sha256(w.read_bytes()).hexdigest()=='429c8e2639764026811cd78c9597cec4919eb254b57d1ccb16c0c357e397ed34'
    old={key(r):r for r in json.loads(q.read_text())['rows'] if r['method']=='picard'}
    base={key(r):r for r in json.loads(w.read_text())['rows']}
    params=list(product((1,2,3),(F(1,100),F(1,10)),(F(1,1000),F(1,20)),(4,8),(F(1,50),F(2,25))))
    ledger=[]; best={}; stats=[]
    for M in (32,64,128):
        level=[]
        for prm in params:
            rows=trial(prm,[old[(*prm,s)] for s in (False,True)],[base[(*prm,s)] for s in (False,True)],M)
            for r in rows:
                k=key(r); assert F(r['E1'])<=F(r['old_E1']) and F(r['S'])<=F(r['old_S'])
                assert not r['old_pass'] or r['passed']
                if k not in best: best[k]=dict(r)
                else:
                    t=best[k]
                    for name in ('E0','E1','S','Av'):
                        if F(r[name])<F(t[name]): t[name]=r[name]
                    t['boot']=8*F(t['E1'])<F(t['nu'])
                    t['passed']=t['boot'] and F(t['S'])<threshold
                    t['M']=M
                level.append(r)
        ledger.extend(level)
        for s in (False,True):
            rr=[r for r in best.values() if r['soft']==s]
            st=dict(M=M,soft=s,n=len(rr),boot=sum(r['boot'] for r in rr),passed=sum(r['passed'] for r in rr),
                    level_positive_cells=sum(r['positive_cells'] for r in level if r['soft']==s),
                    median_E1_ratio=float(median(F(r['E1'])/F(r['old_E1']) for r in rr)),
                    median_S_ratio=float(median(F(r['S'])/F(r['old_S']) for r in rr)))
            stats.append(st);print(st,flush=True)
    rows=list(best.values())
    for s in (False,True):
        for r in rows:
            if r['soft']!=s or r['passed']:continue
            print('remaining',r['geo'],r['A'],r['h'],r['K'],r['nu'],'soft',s,
                  '8E1/nu',float(8*F(r['E1'])/F(r['nu'])),'S',float(F(r['S'])),flush=True)
    out=dict(scope='T3 conditional or certified finite windows; R3 OPEN',parameters=len(params),stats=stats,rows=rows,levels=ledger)
    p=HERE/'results27.json';p.write_text(json.dumps(out,indent=2)+'\n')
    print('sha256',hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=='__main__':main()
