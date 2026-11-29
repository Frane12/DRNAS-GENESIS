"""Positive and injected cases for alternative certificate branches."""
import copy,json
from pathlib import Path
from nhc import digest
from nhc_verify import check
from reasoning_engine import run
from universal_engine import run as universal_solve
marker='UNIVERSE_PROVED_NONSINGULAR'
rows=[]
def record(name,ok):rows.append({'name':name,'ok':bool(ok)})
cases=[('reasoning','routh',{'kind':'linear','system':{'A':[[-1,0],[0,-2]]}},'CERTIFIED_STABLE'),('reasoning','routh_negative',{'kind':'linear','system':{'A':[[1,0],[0,-2]]}},'CERTIFIED_NOT_STRICTLY_STABLE'),('reasoning','minus_one',{'kind':'linear','system':{'B':[[-1,0],[0,0]]}},'CERTIFIED_NOT_STRICTLY_STABLE'),('reasoning','algebra',{'kind':'algebra','n':1,'equations':[[[1,[1]]],[[1,[1]],[-1,[0]]]]},'CERTIFIED_INCONSISTENT'),('universal','quadratic',{'A':[[1,0],[0,-2]]},'CERTIFIED_NOT_STRICTLY_STABLE'),('universal','spectral',{'A':[[1,0,0],[0,-2,0],[0,0,-3]]},'CERTIFIED_NOT_STRICTLY_STABLE')]
for e,name,t,expected in cases:
 c=(run if e=='reasoning' else universal_solve)(t)
 r=check(e,t,c);record(name+'/clean',r.get('claim')==expected and r.get('accepted') is True)
 if not r.get('accepted'):continue
 p=r['proof']; record(name+'/top',marker not in json.dumps(check(e,t,dict(c,unverified=marker))))
 for k in p:
  z=copy.deepcopy(p);z[k]={'arbitrary':marker};a=check(e,t,z);record(name+'/typed/'+k,a=={'accepted':False})
result={'total':len(rows),'passed':sum(r['ok'] for r in rows),'rows':rows};Path('nhc_variants_results.json').write_text(json.dumps(result,indent=2));print(result);raise SystemExit(result['total']!=result['passed'])
