#!/usr/bin/env python3
"""Independent high-precision replay of the saved best Markov network.
Requires mpmath. Reads serialized model, not original simulation arrays.
"""
import json
from pathlib import Path
import mpmath as mp
mp.mp.dps=60
folder=Path(__file__).parent
r=json.loads((folder/'drnas_carnot01_results.json').read_text())
a=r['networks']['closest']; n=a['states']; D=lambda x:mp.mpf(str(x)); E=list(map(D,a['energies_over_kB'])); th=D(a['Th']); tc=D(a['Tc']); G=mp.matrix(n,n); lr_error=mp.mpf(0)
for edge in a['edges']:
    i,j,t=edge['i'],edge['j'],edge['type']; f,b=D(edge['rate_forward']),D(edge['rate_backward']); G[i,j]=f;G[j,i]=b
    inv=1/th if t==1 else 1/tc if t==2 else mp.mpf(0)
    lr_error=max(lr_error,abs(mp.log(f/b)+(E[j]-E[i])*inv))
for i in range(n): G[i,i]=-sum(G[i,j] for j in range(n) if i!=j)
B=G.T; rhs=mp.matrix(n,1); rhs[n-1]=1
for j in range(n): B[n-1,j]=1
p=mp.lu_solve(B,rhs); q={1:mp.mpf(0),2:mp.mpf(0),3:mp.mpf(0)}; sigma=mp.mpf(0)
for e in a['edges']:
    i,j,t=e['i'],e['j'],e['type']; f,b=G[i,j],G[j,i]; A=p[i]*f; C=p[j]*b; q[t]+=(A-C)*(E[j]-E[i]); sigma+=(A-C)*mp.log(A/C)
w=-q[3]; bound=1-tc/th; eta=w/q[1]; result={k:mp.nstr(v,30) for k,v in {'efficiency':eta,'carnot':bound,'gap':bound-eta,'entropy_from_currents':sigma,'entropy_from_baths':-q[1]/th-q[2]/tc,'energy_residual':abs(sum(q.values())),'local_detailed_balance_serialization_error':lr_error}.items()}; assert w>0 and q[1]>0 and eta<bound and sigma>=0; (folder/'drnas_carnot01_verification.json').write_text(json.dumps(result,indent=2)+'\n'); print(result)
