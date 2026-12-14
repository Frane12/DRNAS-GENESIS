"""Finite conditional sensitivity experiment on the recorded comparison, no PDE claim."""
from self42 import *
def decode(z):
    keys=('g','H','m','r0','r1')
    return dict({k:F(z[k]) for k in keys},dual=[(L,F(c)) for L,c in z['dual']],phase=dict(rate=F(z['phase']['rate'])))
def probe(d,skip):
    a=b=F(0);count=0;B24=None
    for j,cell in enumerate(d['cells']):
        z=velocity_gradient(decode(cell),'phase')
        if j//4==skip:
            # Hypothetically halve every residual amplitude in four consecutive cells.
            z.update(r0=z['r0']/2,r1=z['r1']/2,dual=[(l,c/4) for l,c in z['dual']])
        for i in range(16):
            t=step42(a,b,z)
            if t is None:return dict(b24=B24,through=F(count,16),censored=False)
            a,b=t['a'],t['b'];count+=1
            if count==384:B24=b
        if B24 is not None:break
    return dict(b24=B24)
if __name__=='__main__':
    if not __debug__:raise SystemExit('enable assertions')
    from concurrent.futures import ProcessPoolExecutor
    d=json.loads((HERE41/'r24-self.json.out').read_text())
    with ProcessPoolExecutor(max_workers=4) as pool:
        out=list(pool.map(probe,[d]*7,range(-1,6)))
    B=out[0]['b24'];assert B==F(d['paths']['phase']['trace'][383]['b'])
    items=[dict(first=4*i+1,last=4*i+4,b24=r['b24'],reduction=float(1-r['b24']/B)) for i,r in enumerate(out[1:])]
    print(items)
    (HERE41/'sensitivity.json').write_text(json.dumps(dict(b24=B,blocks=items),default=str,indent=2)+'\n')
