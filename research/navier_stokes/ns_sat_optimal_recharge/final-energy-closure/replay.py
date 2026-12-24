"""Replay audited sampled-window arithmetic. Input: accepted-rows.json.
No integration or interpolation; J is the archived stage quadrature of H_+^2/Z^3.
"""
import json, math, sys
from pathlib import Path
src=json.loads(Path(__file__).with_name('accepted-rows.json').read_text())
def window(s,t,nu,k,kind):
    f=lambda r:r['Z']*(r['E'] if k=='EZ' else 1)
    ratio=f(t)/f(s); c=s['E']-t['E']; j=t['J']-s['J']; log=math.log(ratio)
    return dict(key=k,kind=kind,**{'from':s['t'],'to':t['t']},ratio=ratio,c=c,j=j,log=log,cs=c*j/(nu*log*log/4))
out={}
for lane, item in src.items():
    nu=item['nu']; rows=item['rows']; ww=[]
    for k in ['Z','EZ']:
        f=lambda r:r['Z']*(r['E'] if k=='EZ' else 1)
        s=rows[0]; anchor=s
        for i,t in enumerate(rows[1:],1):
            if f(t)>=2*f(anchor):
                p=rows[i-1]
                w=window(anchor,t,nu,k,'sampled_doubling_overshoot')
                w.update(bracket=[p['t'],t['t']],first_observed_crossing_bracket_only=dict(cost=[anchor['E']-p['E'],anchor['E']-t['E']],dJ=[p['J']-anchor['J'],t['J']-anchor['J']]))
                ww.append(w); anchor=t
        t=rows[-1]
        if t['t']>anchor['t']:ww.append(window(anchor,t,nu,k,'partial'))
        for s,t in zip(rows,rows[1:]):
            if s['t']>=.05 and t['t']-s['t']>=.009:ww.append(window(s,t,nu,k,'adjacent_sample'))
    out[lane]=ww
print(json.dumps(out,indent=2))
