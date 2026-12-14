"""Reconstruct the scalar comparison, with separate sources on the original clock."""
from adapt import HERE,F,up,advance,audit,json,sys
from check28 import sexp

def counts(o,base):
    # Split the numerical upper comparison (including every rounding remainder).
    # All source contributions and their sum are computed over the rationals.
    cells=o['cells']
    nu=F(o['case']['nu']);a=F(0);steps=[];G=HA=F(0)
    for z in cells:
        r=z['geometry'][base]
        g,H,A,endpoint=[F(r[k]) for k in ('g','H','A','a_end')]
        dt=F(z['dt']);r0=F(z['r0'])
        G+=dt*g;HA+=dt*H*A
        E=sexp((g-nu)*dt)
        source=dt*r0*(1+E)/2
        remainder=endpoint-(a*E+source)
        assert remainder>=0 and (endpoint,A)==advance(a,(g-nu)*dt,dt*r0)
        steps.append((E,source,remainder))
        a=endpoint
    amp=F(1);noise=F(0);terms=[]
    for E,source,remainder in reversed(steps):
        terms.append(amp*source)
        noise+=amp*remainder
        amp*=E
    terms.reverse()
    assert sum(terms)+noise==a
    maximum=max(range(len(terms)),key=terms.__getitem__)
    # Descriptive rounded numbers only. No decisions use binary floats.
    return dict(integral_g=float(G),integral_HA=float(HA),gain=float(amp),
                terminal_a=float(a),rounding_share=float(noise/a),
                peak_source_cell=maximum+1,peak_source_share=float(terms[maximum]/a),
                shares_by_32=[float(sum(terms[i:i+32])/a) for i in range(0,len(terms),32)],
                first8_share=float(sum(terms[:8])/a),first16_share=float(sum(terms[:16])/a))

def explain(o):
    audit(o)
    cells=o['cells']; t=o['routes']['combined']; j=t['completed']
    dt=F(cells[0]['dt'])
    summary=dict(cells_evaluated=len(cells),covered=j,time=float(j*dt),
                 full_time=float(128*dt),i1=float(sum(F(z['r1'])*dt for z in cells)),
                 geometry={k:counts(o,k) for k in ('original','gram')})
    if j<len(cells):
        z=cells[j]; last=z['geometry']['gram']
        r=F(z['r1']); A=F(last['A']);H=F(last['H'])
        summary.update(failure_cell=j+1,entry_b=float(F(t['trace'][-1]['end'])) if j else 0,
                       r1=float(r),HA=float(H*A),mA2=float(F(z['m'])*A**2),
                       outside_squared_share=float(F(z['outside2'])/r**2) if z.get('outside2') is not None else None)
    if j==128:summary.update(S=[float(F(v)) for v in t['S']],passed=t['passed'])
    return summary

if __name__=='__main__':
    if not __debug__:raise SystemExit('Assertions required')
    for key in sys.argv[1:]:
        print(key,json.dumps(explain(json.loads((HERE/(key+'.json')).read_text()))))
