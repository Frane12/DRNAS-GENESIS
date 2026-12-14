"""Reproducible, targeted replacement of 480 pairs on H12. Reference clock and budget unchanged."""
from pathlib import Path
import sys
HERE41=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE41.parent/'RAW-H12-DISSIPATION40'))
from dissipate import support,geom,h,nu,prev,F,up,CG,sexp,rt,q2,Q,series,field,json,case
from collections import defaultdict
def ranking(source):
    base=support('weight960')
    rows=[]
    for i,(pol,fa) in enumerate(source):
        if i>=24:break
        g=geom(pol)[0]
        r=rt(sum(q2(k)*x*x for k,x in fa.items()))
        rows.append((fa,sexp(CG*g*h),r))
    assert len(rows)==24
    def select(n):
        score=defaultdict(F);w=F(1)
        for fa,E,r in reversed(rows[:n]):
            for k,x in fa.items():
                if k not in base and k>prev.neg(k):
                    score[k]+=up(w*q2(k)*x*x/r)
            w=up(w*E)
        return prev.enrich(base,score,480)
    assert select(16)==support('weight1920')
    return select(24)
def chosen(key):
    if key=='r16':return support('weight1920')
    assert key=='r24'
    s=set(map(tuple,json.loads((HERE41/'r24.json').read_text())))
    assert len(s)==1920 and s>=support('weight960') and all(q2(k)>0 and prev.neg(k) in s for k in s)
    return s
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    if '--fast' in sys.argv:
        import fast
        fast.enable()
    assert chosen('r24')==ranking(series(support('weight960'),24))
    print('H12_SUPPORT_MATCH',len(chosen('r16')&chosen('r24'))//2,flush=True)
