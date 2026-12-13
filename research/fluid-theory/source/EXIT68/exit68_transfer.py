"""EXIT68 integrated reconstruction mass bounds; exact-reference errors remain open."""
from fractions import Fraction as F
import math,json
from pathlib import Path
import numpy as np
base=Path(__file__).resolve().parent
h=F(1,2);dt=F(1,10);T=F(12,5)
def mass(v):
    S=2**32
    a=np.rint(np.stack((v.real,v.imag),axis=-1)*S).astype(np.int64).reshape(-1,6)
    assert np.max(np.abs(a))<2**29
    s=np.sum(a*a,axis=1)
    return h**3*F(sum(math.isqrt(int(x))+3 for x in s),S)
def main():
    rows=[]
    def checkpoint(t,p1,d2):rows.append((mass(p1),mass(d2)))
    path=base.parent/'EXIT64'/'exit64_pilot.py';code=path.read_text();needle='p1=h+d1; p2=p1+d2; F=diff(p1,d2); rows.append';assert code.count(needle)==1
    code=code.replace(needle,'p1=h+d1; p2=p1+d2; F=diff(p1,d2); checkpoint(t,p1,d2); rows.append')
    ns={'__name__':'exit64_import','checkpoint':checkpoint};exec(compile(code,str(path),'exec'),ns);ns['run'](12,.5,.1)
    assert len(rows)==25
    trap=lambda w:dt*(sum(w[1:-1])+(w[0]+w[-1])/2)
    ma,mb=(trap([r[j] for r in rows]) for j in (0,1))
    out=dict(status='integrated mass bounds for affine-time tent reconstructions of binary64 node arrays; no true reference error enclosure',M1_integral=str(ma),D2_integral=str(mb),M1_integral_decimal=float(ma),D2_integral_decimal=float(mb),rows=[dict(t=str(i*dt),M1_upper=str(a),D2_upper=str(b)) for i,(a,b) in enumerate(rows)])
    (base/'exit68_mass.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k!='rows'},flush=True)
if __name__=='__main__':main()
