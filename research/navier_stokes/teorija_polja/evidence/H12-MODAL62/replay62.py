"""MODAL62: paired rational scalar replay on the frozen MODAL60 archive.
No new PDE integration, no independent rederivation of phase/residual envelopes.
"""
import json, hashlib, zipfile, sys
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
base=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(base/'QUARTER-POOL56'))
sys.path.insert(0,str(base/'H12-SHIFT58'))
from parent_audit import S, NU, H, CG, CP, CS, rt, transfer, k45
from check58 import residual_cap
ZIP='c5e2b3dcccfb6431c7b4634c2c9c5856128841299601230718bb6c8e005af856'
RAW='83be5232f92779f561425510fe8ad27ac03cdd5df442212f99bda8c30f85b872'
RANK='f7f0b79961392992bfb4169465bb0d624542425a03943c338384c4b146e1af26'
def sha(b):return hashlib.sha256(b).hexdigest()
p=Path(sys.argv[1]);assert sha(p.read_bytes())==ZIP
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    def member(name):
        names=[x for x in z.namelist() if Path(x).name==name]
        assert len(names)==1,(name,names)
        return z.read(names[0])
    raw=member('candidate60.json'); rankraw=member('rank60.json')
    assert sha(raw)==RAW and sha(rankraw)==RANK
    dec=json.loads(member('decision60.json'))
    assert dec['candidate_sha256']==RAW and dec['rank_sha256']==RANK and dec['changed_pairs']==96
j=json.loads(raw);rank=json.loads(rankraw);n=j['parts'];rows=j['rows'];trace=j['trace']
assert F(len(trace),n)==F(j['through'])
assert n==16 and F(j['h'])==H and j['budget']==6144 and len(rows)==70 and len(trace)==1109
assert j['case']==rank['case'] and F(j['through'])==F(1109,16) and F(j['negative'])==F(1093,16)
assert j['case']['seed']==417150 and F(j['case']['nu'])==NU and F(j['case']['amplitude'])==F(2,25)
assert rows[0]['start']=='1519b11ea71239940b371530d73e72601a846a18bf633481e99b7b9d30598198'
assert [r['j'] for r in rows]==list(range(1,71))
assert all(x['end']==y['start'] for x,y in zip(rows,rows[1:]))
support=set(map(tuple,j['support']))
assert len(support)==len(j['support'])==6144 and all(tuple(-i for i in v) in support for v in support)
assert support==set(map(tuple,rank['base']))|{q for k in map(tuple,rank['pairs']) for q in (k,tuple(-i for i in k))}

def coeff(row):
 c=row['cell'];g=min(F(c['g']),F(c['phase']['rate']));ell=min(CG*F(c['g']),F(c['phase']['rate']));m=min(F(c['m']),F(row['lap']['rate']));r0,r1,hc=map(F,(c['r0'],c['r1'],c['H']));return c,g,ell,m,r0,r1,hc

def sign(row,k,A,B,ell):
 r=row['rates'];m1,m2,m3,m4=map(F,r['M'])
 return F(r['zmax'][k])+F(r['dual'])+ell*(min(rt(m1)*B,2*rt(m2)*A)+B*B)+2*NU*min(rt(m3)*B,rt(m4)*A)+max(0,k45(B))*B*B

DT=H/n; a=b=F(0); fail=[]; mins=[None]*3; methods=Counter(); neg=0
for i,t in enumerate(trace):
 cell,k=divmod(i,n); assert [t['cell'],t['index']]==[cell+1,k+1]
 row=rows[cell];c,g,ell,m,r0,r1,hc=coeff(row)
 A,B,R,an,bn,hi=(F(t[x]) for x in ('A','B','R','a','b','hi'))
 assert min(a,b,A,B,R,an,bn)>=0 and A==max(a,an) and B==max(b,bn)<R
 if t['lam'] is None: sa=an-transfer(a,DT*(g-NU),DT*r0)
 else:
  L=t['lam'];cost=dict((l,F(v)) for l,v in c['dual'])[L];sa=an*an-transfer(a*a,2*DT*(g+NU*L),2*DT*cost)
 method=t['method'];methods[method]+=1
 if method=='norm': sb=bn-transfer(b,DT*(ell+k45(R)),DT*(hc*A+r1))
 elif method=='square': sb=bn*bn-transfer(b*b,2*DT*(ell+k45(R)),2*DT*(m*A*A+r1*R))
 else:
  assert method=='tangent'; delta,L,y=t['delta'],t['L'],F(t['y']); assert delta in (0,1) and L>=1 and y>0
  cc=CS if delta==0 else CP; mu=3*cc*R/(4*y);rem=NU-mu;assert rem>=0
  alpha=ell+cc*R*y**3/4+mu*delta-2*rem*L;force=(m+rem*L**2)*A*A+r1*R
  sb=bn*bn-transfer(b*b,2*DT*alpha,2*DT*force)
 sz=hi-sign(row,k,A,B,ell)
 for ix,val in enumerate((sa,sb,sz)):
  if val<0:fail.append([cell+1,k+1,ix,float(val)])
  mins[ix]=val if mins[ix] is None else min(mins[ix],val)
 if neg==i and hi<0:neg+=1
 a,b=an,bn
assert [a,b]==[F(j['terminal_a']),F(j['terminal_b'])] and F(neg,n)==F(j['negative'])
print('archived replay:',len(trace)*3,'checks; failures',len(fail),'min slacks',[float(x) for x in mins],flush=True)
assert not fail,fail[:5]

def advance_bound(start,alpha,force,dt,square):
    theta=dt*alpha*(2 if square else 1)
    if abs(theta)>2:return None
    out=transfer(start,theta,dt*force*(2 if square else 1))
    return rs(out) if square else up(out)
def step(a,b,row,dt,absorb,old_R=None,old_t=None):
    c,g,ell,m,r0,r1,hc=coeff(row)
    ac=[]
    v=advance_bound(a,g-NU,r0,dt,False)
    if v is not None:ac.append(v)
    for L,v in c['dual']:
        t=advance_bound(a*a,g+NU*L,F(v),dt,True)
        if t is not None:ac.append(t)
    if not ac:return None
    an=min(ac);A=max(a,an)
    center=max(1,int((b/A)**2)) if A else 1
    Ls=sorted({0,1,max(1,center//2),center,center+1})
    eps=F(1,10**18);R=up(b+max(dt*r1,eps))
    for tries in range(20):
        if tries==12 and old_R is not None and old_R>b:R=old_R
        candidates=[]
        def add(alpha,force,method,t=F(0),pars=None,square=True):
            val=advance_bound(b*b if square else b,alpha,force,dt,square)
            if val is not None:candidates.append((val,method,t,pars))
        alpha=ell+k45(R)
        add(alpha,m*A*A+r1*R,'square')
        add(alpha,hc*A+r1,'norm',square=False)
        for cc,delta in ((CS,0),(CP,1)):
            for frac in (F(1,4),F(1,2),F(3,4),F(7,8)):
                mu=NU*frac;eta=NU-mu;y=3*cc*R/(4*mu)
                assert y>0 and eta>0
                for L in Ls:
                    al=ell+cc*R*y**3/4+mu*delta-2*eta*L
                    cap,t=residual_cap(r0,r1,A,R,F(L),eta) if absorb else (r1*R,F(0))
                    ff=(m+eta*L*L)*A*A+cap
                    add(al,ff,'shift' if t else 'tangent',t,dict(delta=delta,L=L,y=str(y),mu=str(mu),eta=str(eta),cap=str(cap),old_cap=str(r1*R)))
        # Include the archived tangent in the identical candidate menu of both arms.
        if old_t is not None and old_t.get('method')=='tangent':
            delta,L,y=old_t['delta'],old_t['L'],F(old_t['y'])
            cc=CS if delta==0 else CP
            mu=3*cc*R/(4*y);eta=NU-mu
            if eta>=0:
                al=ell+cc*R*y**3/4+mu*delta-2*eta*L
                cap,t=residual_cap(r0,r1,A,R,F(L),eta) if absorb else (r1*R,F(0))
                add(al,(m+eta*L*L)*A*A+cap,'archived_shift' if t else 'archived_tangent',t)
        if not candidates:return None
        bn,method,t,pars=min(candidates,key=lambda x:x[0]);B=max(b,bn)
        if B<R:return dict(a=an,b=bn,A=A,B=B,R=R,method=method,theta=t,parameters=pars)
        R=up(B+max(eps,(B-b)/100))
    return None


scale=10**22
def up(q):return F(-(-q.numerator*scale//q.denominator),scale)
def rs(q):return up(rt(q))

def run_local(absorb,parts):
    assert parts%16==0
    dt=H/parts
    first=63
    assert F(j['negative'])>=first
    a,b=map(F,(trace[first*16-1]['a'],trace[first*16-1]['b']))
    count=neg=0;events=[];cells=[];failed=None;methods=Counter()
    for cell in range(first,len(rows)):
        row=rows[cell]
        for k in range(parts):
            i=cell*16+k//(parts//16)
            old=trace[i] if i<len(trace) else None
            t=step(a,b,row,dt,absorb,F(old['R']) if old else None,old)
            if t is None:failed=[cell+1,k+1];break
            assert max(b,t['b'])==t['B']<t['R']
            a,b=t['a'],t['b']
            hi=sign(row,k//(parts//16),t['A'],t['B'],coeff(row)[2])
            if neg==count and hi<0:neg+=1
            count+=1;methods[t['method']]+=1
            events.append(dict(cell=cell+1,k=k+1,hi=hi,**t))
        if failed:break
        cells.append(dict(cell=cell+1,a=str(a),b=str(b)))
    out=dict(absorb=absorb,parts=parts,start_after_cell=first,through=str(F(first)+F(count,parts)),signed=str(F(first)+F(neg,parts)),terminal_a=str(a),terminal_b=str(b),failed=failed,methods=dict(methods),cells=cells,events=events)
    print('MODAL62_LOCAL',json.dumps({k:v for k,v in out.items() if k not in ('events','cells')}),flush=True)
    return out

runs=[]
for parts in (16,64,256):
    for absorb in (False,True):
        runs.append(run_local(absorb,parts))
    print('MODAL62_DECISION',parts,'without_shift',runs[-2]['through'],'with_shift',runs[-1]['through'],'vs_frozen',j['through'],flush=True)
out=dict(scope='conditional MODAL60 archived scalar replay; no new PDE residual/phase rederivation or DNS',zip_sha256=ZIP,candidate_sha256=RAW,rank_sha256=RANK,original_checks=3*len(trace),original_failures=fail,original_through=j['through'],original_signed=j['negative'],runs=runs)
Path(__file__).with_name('replay62.json').write_text(json.dumps(out,default=str,indent=2)+'\n')
