"""H12 targeted full residual, viscosity-split comparison, frozen initial data.
Research only. All comparison decisions rational. No error reset between cells.
"""
from pathlib import Path
import sys,json,hashlib
from collections import defaultdict, Counter
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'RAW-STRAIN-ADAPT36'))
from adapt import inputs,prev,F,up,rt,q2,make_row,directional,barrier,advance,CG,threshold,controls
from focus import shift

EPS=F(1,10**18)
FRACS=(F(1,8),F(1,4),F(1,2))
RATIOS=tuple(map(F,('1.001','1.01','1.03','1.07','1.125','1.25','1.5','2','3','4','8')))

def select(case,field,base,budget,style):
    if style=='fixed':
        assert len(base)==budget
        return base
    nu=F(case['nu']); h=1/(128*nu*case['K']**2)
    start=field; data=[]
    for j in range(16):
        pol,raw,start=prev.polynomial(start,base,h,nu)
        fa=prev.resbox(pol,raw,h,nu)
        z,_=make_row(pol,fa,base,case)
        _,(g,_),_=directional(pol,z['g'],z['H'])
        data.append((g,fa))
        print('RANK_CELL',j+1,flush=True)
    rank=defaultdict(F); weight=F(1)
    for g,fa in reversed(data):
        for q,x in fa.items():
            if q not in base:
                score=rt(q2(q))*x
                if style=='weighted': rank[q]+=h*weight*score
                else: rank[q]=max(rank[q],score)
        weight=advance(weight,CG*g*h,F(0))[0]
    new=prev.enrich(base,rank,(budget-len(base))//2)
    assert len(new)==budget and set(field)<=new
    return new

def a_step(a,g,z,h,nu,split):
    end,_=advance(a,h*(g-nu),h*z['r0'])
    method='L2'
    if split:
        for t in FRACS:
            v=nu*t
            sq,_=advance(a*a,2*h*(g-(nu-v)),h*z['rm1sq']/(2*v))
            alt=rt(sq)
            if alt<end:end,method=alt,'Hminus1:'+str(t)
    return end,max(a,end),method

def b_step(b,a,z,h,nu,split):
    z=dict(z,dt=h,A=a)
    old=barrier(b,z,nu)
    best=None if old is None else (old[1],old[2],old[0],old[4])
    if not split:return best
    # 1/2 (b^2)' <= [CG*g+shift(R,(1-t)*nu)] b^2
    # + m*a^2 + low_H1*R + high_L2^2/(4*t*nu).
    # All constants refer to the full continuum error, not a spectral error cut.
    radii=set()
    for r in RATIOS:
        radii.add(up((b+h*z['r1'])*r+EPS))
        radii.add(up(b*r+EPS))
    if best is not None:radii.add(best[2])
    for R in sorted(radii):
        if R<=b:continue
        for t in FRACS:
            theta=h*(CG*z['g']+shift(R,(1-t)*nu))
            if theta>2:continue
            for cut,rlo,rhisq in z['splits']:
                forcing=z['m']*a*a+rlo*R+rhisq/(4*t*nu)
                sq,_=advance(b*b,2*theta,2*h*forcing)
                end=rt(sq);peak=max(b,end)
                if peak<R and (best is None or end<best[0]):
                    best=(end,peak,R,'split:'+str(cut)+':'+str(t))
    return best

def cell_rows(case,field,support,n):
    nu=F(case['nu']);h=1/(n*nu*case['K']**2)
    start=field
    for j in range(n):
        pol,raw,end=prev.polynomial(start,support,h,nu)
        assert pol[0]==start
        fa=prev.resbox(pol,raw,h,nu)
        z,_=make_row(pol,fa,support,case)
        _,(g,H),m=directional(pol,z['g'],z['H'])
        K=case['K']
        z.update(g=g,H=H,m=m,dt=h,rm1sq=sum(x*x/q2(q) for q,x in fa.items()),
                 splits=[(c,rt(sum(q2(q)*x*x for q,x in fa.items() if q2(q)<=c*c)),
                          sum(x*x for q,x in fa.items() if q2(q)>c*c)) for c in (0,K,2*K)])
        action=[up(prev.signed_action(pol,K,nu,h,s)) for s in (False,True)]
        yield z,action
        start=end

def run(budget,n,style,split):
    case,field,base=inputs('H12-320' if style=='fixed' else 'H12-240')
    assert case['id']=='H12' and F(case['nu'])==F(1,200)
    controls();prev.controls(case)
    support=select(case,field,base,budget,style)
    nu=F(case['nu']); K=case['K']; donors=prev.donors(field,K)
    h=1/(n*nu*K*K); a=b=F(0); peak=F(0); act=[F(0),F(0)]
    delta=[F(0),F(0)]; trace=[]; methods=Counter(); stop=None
    for j,(z,actions) in enumerate(cell_rows(case,field,support,n)):
        accepted=None
        # Refine only the scalar comparison, with a continuous reference and
        # unchanged full-cell uniform coefficients. Retry from the same input.
        for pieces in (1,2,4,8,16,32):
            aa,bb=a,b; rows=[]; caps=[F(0),F(0)]
            for i in range(pieces):
                dt=h/pieces
                an,A,am=a_step(aa,z['g'],z,dt,nu,split)
                result=b_step(bb,A,z,dt,nu,split)
                if result is None:break
                end,B,R,bm=result
                assert max(bb,end)==B<R and an<=A
                rows.append(dict(part=i+1,a_in=aa,b_in=bb,a_end=an,A=A,b_end=end,B=B,R=R,a_method=am,b_method=bm))
                caps[0]=max(caps[0],A);caps[1]=max(caps[1],B)
                aa,bb=an,end
            if len(rows)==pieces:
                accepted=(aa,bb,rows,caps,pieces);break
        if accepted is None:
            stop=dict(cell=j+1,incoming_a=a,incoming_b=b,r0=z['r0'],r1=z['r1'],g=z['g'],m=z['m'])
            break
        a,b,rows,(A,B),pieces=accepted
        peak=max(peak,B)
        for row in rows:methods[row['b_method']]+=1
        for i,(BU,VU) in enumerate(z['amps']):
            cu=(4,1)[i];c=F(15,16)
            eu=min(A,rt(cu)*B/K)
            ha=min(rt(c)*eu,rt(max(c/4,(1-c)*cu))*B/K)
            dd=min(c*(BU*eu+eu*eu/2),VU*ha+ha*ha/2)
            delta[i]=max(delta[i],dd)
            act[i]+=actions[i]
        trace.append(dict(cell=j+1,h=h,r0=z['r0'],r1=z['r1'],rm1sq=z['rm1sq'],g=z['g'],H=z['H'],m=z['m'],splits=z['splits'],amps=z['amps'],actions=actions,parts=rows))
        print('H12_CELL',j+1,'/',n,'equiv128',float(F(128*(j+1),n)),'b',float(b),'a',float(a),'parts',pieces,flush=True)
    out=dict(scope='targeted T3 full residual, not independent holdout or R3 proof',case=case,budget=budget,reference_cells=n,ranking=style,split=split,completed=len(trace),equiv128=F(128*len(trace),n),time=h*len(trace),peak_b=peak,terminal_b=b,methods=dict(methods),stop=stop,trace=trace,support=sorted(support))
    if len(trace)==n:
        assert n*h==1/(nu*K*K)
        scores=[up((act[i]+2*delta[i])/F(donors[i]['B0'])) for i in range(2)]
        out.update(scores=scores,threshold=threshold,passed=[x<threshold for x in scores])
    else:out['passed']=None
    raw=json.dumps(out,default=str,sort_keys=True)+'\n'
    path=HERE/('h12-%s-%s-%s-%s.json'%(budget,n,style,int(split)))
    path.write_text(raw)
    print('H12_CLOSURE40_RESULT',json.dumps({k:v for k,v in out.items() if k not in ('trace','support')}|{'sha256':hashlib.sha256(raw.encode()).hexdigest()},default=str),flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    run(int(sys.argv[1]),int(sys.argv[2]),sys.argv[3],bool(int(sys.argv[4])))
