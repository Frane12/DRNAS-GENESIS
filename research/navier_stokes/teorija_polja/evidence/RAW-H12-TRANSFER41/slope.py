"""Refine only the instantaneous slope, using recorded velocity and gradient caps."""
from self42 import *
from sensitivity import decode
def sharper(obj,ver,mode):
    path=obj['paths'][mode];neg=0;worst=None;first=None;extra=[]
    for j,t in enumerate(path['trace']):
        cell=obj['cells'][j//16]
        z=velocity_gradient(decode(cell),mode)
        u=obj['rates'][j//16]
        A=F(t['A']);B=F(t['B'])
        d,m2,m3,m4=map(F,u['M'])
        q=z['linear']
        prod=q*rt(d)*B
        tight=min(prod,2*q*rt(m2)*A)
        square=q*B**2
        cross=2*nu*min(rt(m3)*B,rt(m4)*A)
        self_cost=max(0,shift(B,nu) if ver==41 else envelope(B)[0])*B**2
        common=F(u['zmax'][j%16])+F(u['dual'])+square+cross+self_cost
        assert up(common+prod)==F(t['hi'])
        hi=up(common+tight)
        assert hi<=F(t['hi'])
        part=dict(index=j+1,hi=hi,old=F(t['hi']),reference=F(u['zmax'][j%16]),dual=F(u['dual']),
                  linear_before=prod,linear_after=tight,square=square,cross=cross,self_cost=self_cost)
        if neg==j and hi<0:
            neg+=1
            if worst is None or worst['hi']<hi:worst=part
            if j>=path['negative']:extra.append(part)
        elif first is None:first=part
    return dict(negative_parts=neg,negative_cells=F(neg,16),time=neg*h/16,original_time=path['negative_time'],worst=worst,first=first,gained=len(extra),first_extra=extra[0] if extra else None)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    out={}
    for ver in (41,42):
        for lab in ('r16','r24'):
            obj=json.loads((HERE41/(lab+('-self' if ver==42 else '')+'.json.out')).read_text())
            for mode in ('gram','phase'):
                k=f'{ver}-{lab}-{mode}'
                v=out[k]=sharper(obj,ver,mode)
                print(k,v['negative_cells'],float(v['time']),float(v['worst']['hi']),v['gained'])
    (HERE41/'slope.json').write_text(json.dumps(out,default=str,indent=2)+'\n')
