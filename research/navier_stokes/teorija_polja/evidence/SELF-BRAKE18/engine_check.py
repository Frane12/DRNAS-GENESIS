import json,sys
from fractions import Fraction as F
from pathlib import Path
sys.path.insert(0,sys.argv[1])
from common import nhc
from finite import query
import genesis,nemesis,sympy as sp
out=Path(sys.argv[2]);out.mkdir()
z,d,p,v=sp.symbols('Z D P nu',positive=True)
src=[dict(B=1,Pt=-4*z*d,Zt=2*p*d,Dt=3*p*z),
 dict(Pt=1,S=-1,H=1,V=-v),dict(Zt=1,One=-p,OneNu=v*d),dict(Dt=1,N=-1,L=2*v)]
rr=[{(k,0,0):x for k,x in row.items()} for row in src]
e=genesis.Engine(rr,['B','S','H','V','One','OneNu','N','L'],axes=(),max_order=0,budget=1000)
relation,_=e.discover()
assert relation and genesis.verify(rr,relation)
coef=relation.row[('B',0,0)]
norm={k[0]:sp.cancel(x/coef) for k,x in relation.row.items()}
assert norm==dict(B=1,S=-4*z*d,H=4*z*d,V=-4*v*z*d,One=2*p*p*d,OneNu=-2*p*v*d*d,N=3*p*z,L=-6*p*z*v)
ne=[]
for sign in (1,-1):
 task=dict(kind='nonnegative',n=1,box=[['1/4','4']],polynomial=[[str(sign*c),[k]] for k,c in enumerate((-24,-8,32))])
 cert,mode,n=nemesis.challenge('reasoning',task,budget=64,seconds=1)
 assert cert and cert['status']=='CERTIFIED_COUNTEREXAMPLE'
 h=nhc.assess('reasoning',task,[cert],seconds=4)
 assert h['status']=='PASS'
 ne.append(dict(sign=sign,witness=cert['proof']['point'],nhc=h['status']))
cs=list(map(F,['1/4','1/2','3/4','1','5/4','3/2','2']))
active=[c/4-F(1,32)*(2+4*c*c)/2>0 for c in cs]
pos=[2*c*c>2 for c in cs];neg=[2*c*c<2 for c in cs]
q=[query(out,'active_positive_visc',active,pos,'Active positive viscosity efficiency'),query(out,'active_negative_visc',active,neg,'Active negative viscosity efficiency'),query(out,'impossible_both',pos,neg,'simultaneous opposite strict signs')]
assert [x['core']['status'] for x in q]==['SAT','SAT','UNSAT']
s=dict(scope='FINITE_CATALOG_ONLY_FOR_CORE_NS_SAT',genesis_replayed=True,nemesis=ne,
  core=[(x['name'],x['core']['status'],x['DRNAS_SAT'],x['selected']) for x in q])
(out/'summary.json').write_text(json.dumps(s,indent=2)+'\n');print(s)
