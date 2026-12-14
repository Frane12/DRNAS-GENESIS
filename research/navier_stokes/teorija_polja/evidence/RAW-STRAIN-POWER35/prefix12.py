"""Diagnostic H12 prefix, no claim of action or full-window continuation."""
from focus import BASE,PARENT,prev,F,up,rt,advance,radii,CG,q2,json
def prefix(case,field,support,M=128):
    nu=F(case['nu']); dt=1/(nu*case['K']**2*M)
    start=dict(field)
    a=b=F(0);trace=[]
    for j in range(M):
        pol,raw,end=prev.polynomial(start,support,dt,nu)
        assert pol[0]==start
        va=prev.refbox(pol);fa=prev.resbox(pol,raw,dt,nu)
        energy=sum(x*x for x in fa.values())
        r0=rt(energy)
        r1=rt(sum(q2(q)*x*x for q,x in fa.items()))
        inside=rt(sum(q2(q)*x*x for q,x in fa.items() if q in support))
        outside=rt(sum(q2(q)*x*x for q,x in fa.items() if q not in support))
        g=up(sum(rt(q2(q))*x/2 for q,x in va.items()))
        H=up(sum(q2(q)*x for q,x in va.items()))
        a,A=advance(a,(g-nu)*dt,r0*dt)
        z=dict(dt=dt,g=g,H=H,A=A,r1=r1)
        result=radii(b,z,nu,CG)
        row=dict(j=j,r1=str(r1),inside=str(inside),outside=str(outside),
                 A=str(A),HA=str(H*A),g=str(g),incoming=str(b),covered=result is not None)
        trace.append(row)
        if result is None:break
        cap,endB,peak,arg=result
        assert b<=peak<cap and endB<=peak
        row.update(end=str(endB),peak=str(peak),cap=str(cap))
        b=endB
        start=end
    return dict(total_cells=M,dt=str(dt),modes=len(support),support=sorted(support),
                covered=sum(t['covered'] for t in trace),trace=trace)
def refine(case,field,support,rank):
    # Include the entire initial nonlinear support before adding ranked modes.
    targets=set(prev.first_support(field,1000))|support
    s=prev.enrich(targets,rank,120-len(targets)//2)
    assert len(s)==240
    result=prefix(case,field,s)
    print('H12 prefix',result['modes'],result['covered'],result['trace'][0],flush=True)
    (BASE/'H12_prefix.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    case=json.loads((PARENT/'protocol.json').read_text())['cases'][11]
    field=prev.initial_general(case)
    s0=prev.first_support(field,16)
    s=prev.enrich(s0,prev.make_cells(case,field,64,s0)[3],16)
    refine(case,field,s,prev.make_cells(case,field,128,s)[3])
