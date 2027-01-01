from direction import load,S,units,root,ceil,represented
import json,sys
def solve(path,channel=1,C=385,micro=0,margin=3):
    meta,rows=load(path)
    N=meta['N'];U=units(meta['den'])
    with open(path+'.gram') as f:gram=[json.loads(line) for line in f]
    assert len(gram)==len(rows)
    E=micro*S//10**6
    threshold=100*S//C
    trace=[];ends=[];stop=None
    for j,((V,R,X,end,*_),g) in enumerate(zip(rows,gram),1):
        eta=E+margin*S//1000
        beta=S//10-ceil(C*eta,1000)-S//1000
        if beta<=0:stop='beta';break
        total=sum(V.values());top=len(g[channel])
        assert 25<=top<=144 and {n for n,b in enumerate(g[channel]) if b>=0}==represented(top)
        # The analytic tail includes every direction outside the enumerated ball.

        tail=0
        if total**2>beta**2*top:
            if total**2<=4*beta**2*top:
                tail=max(0,root(total**2*top)-beta*top)
            else:tail=ceil(total**2,4*beta)
        c=tail;winner=-1
        for n,b in enumerate(g[channel]):
            if b<0:continue
            val=min(root(total*total*n),b*(S//U)+root(n*g[0]**2))-beta*n
            if val>c:c=val;winner=n
        if c>=N*S:stop='denominator';break
        E=ceil((N*E+sum(R.values()))*S,N*S-c)
        if E>=eta:stop='first exit';break
        trace.append([j,eta,beta,c,winner,E,tail])
        if end!=None:
            ends.append(dict(j=j,T=j/N,X=end,E=E,entry=end+E,PASS=end+E<threshold))
    return dict(den=meta["den"],method=['','joint','separate'][channel],scale=S,N=N,C_milli=C,threshold=threshold,r0_micro=micro,margin_milli=margin,trace=trace,stop=stop,ends=ends)
if __name__=='__main__':
    for p in sys.argv[1:]:
        for c in (385,500):
            for method in (1,2):
                out=solve(p,method,c)
                print(p,method,c,out['stop'],len(out['trace']))
                for e in out['ends']:
                    if e['T']%1==0 and e['T']>=12:
                        print(e['T'],*[round(e[k]/S,8) for k in ('X','E','entry')],e['PASS'])
