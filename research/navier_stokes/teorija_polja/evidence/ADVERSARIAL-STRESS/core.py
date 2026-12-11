import argparse,json
from pathlib import Path
from fractions import Fraction as Q
def row(a,sense="<="):return dict(a=a,sense=sense,b=0)
def task(p,c):return dict(kind="ns_lemma",premises=p,conclusion=row(c))
def main():
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
 from integration.controller import Controller
 from integration.runtime import Budget,digest
 # d=nu G, e=E', g=G', i=I, p=nu P.
 # x=G E', y=E G', w=(EG)' and c=E G, not free independent rates.
 # Weighted powers x,y are supplied only in separate balance cases.
 bal=[row({'e':1,'d':1},'='),row({'g':1,'i':-2,'p':2},'='),row({'d':-1}),row({'p':-1})]
 product=[row({'w':1,'x':-1,'y':-1},'='),row({'x':1})]
 cases=[('energy_decay',task(bal,{'e':1}),'IMPLICATION_PROVED'),
 ('reject_energy_decay_implies_enstrophy_decay',task(bal,{'g':1}),'IMPLICATION_REFUTED'),
 ('critical_product_if_weighted_growth_bounded',task(product+[row({'x':1,'y':1})],{'w':1}),'IMPLICATION_PROVED'),
 ('reject_energy_decay_implies_product_decay',task(product,{'w':1}),'IMPLICATION_REFUTED')]
 ctrl=Controller(a.out/'state');reports=[]
 for name,t,expected in cases:
  r=ctrl.run(t,Budget(60));v=r.get('ns_lemma',{})
  reports.append(dict(name=name,expected=expected,outcome=v.get('outcome'),checked_claim=v.get('checked_claim'),continuum_R3=v.get('continuum_R3'),task_sha256=digest(t)))
  (a.out/'native.json').write_text(json.dumps(reports,indent=2))
  assert v.get('outcome')==expected and v.get('checked_claim') and not r.get('verified_claims'),reports
 print(json.dumps(reports),flush=True)
if __name__=='__main__':main()
