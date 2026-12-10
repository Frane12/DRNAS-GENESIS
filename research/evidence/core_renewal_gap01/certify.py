"""Audit scalar implications and the sharp viscous square using exact rationals."""
import argparse
from fractions import Fraction as F
import importlib.util
import itertools
import json
from pathlib import Path
import subprocess
import sys


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('root','checker','out'):
        parser.add_argument(name,type=Path)
    args=parser.parse_args()
    args.out.mkdir(exist_ok=True,parents=True)
    spec=importlib.util.spec_from_file_location('rational_checks',args.checker)
    checks=importlib.util.module_from_spec(spec);spec.loader.exec_module(checks)
    row=checks.row
    # a and h are suprema of log gain (all terms, or high minus viscosity) on a block.
    # c bounds the absolute accumulated low/forcing contribution. d is its initial gap.
    prem=[row({'a':1,'h':-1,'c':-1}),row({'h':1,'a':-1,'c':-1}),row({'d':-1}),row({'c':-1})]
    both=prem+[row({'d':1,'a':-1}),row({'d':1,'h':-1})]
    one=prem+[row({'d':1,'a':-1}),row({'h':1,'d':-1})]
    rev=prem+[row({'a':1,'d':-1}),row({'d':1,'h':-1})]
    cases=[('both_record_upper',both,{'a':1,'h':-1,'c':-1},True),
           ('only_actual_record',one,{'a':1,'d':-1,'c':-1},True),
           ('only_high_record',rev,{'h':1,'d':-1,'c':-1},True),
           ('reuse_the_previous_gap',both,{'a':1,'h':-1,'d':1,'c':-1},False),
           ('drop_low_work',one,{'a':1,'d':-1},False),
           ('summed_renewals',[row({'rise':1,'unpaid':-1,'cost':-1}),
                               row({'cost':1,'kinetic':-1,'forcing':-1})],
                               {'rise':1,'unpaid':-1,'kinetic':-1,'forcing':-1},True)]
    result={}
    for name,premises,coeff,valid in cases:
        out=args.out/name;out.mkdir(exist_ok=True)
        target=row(coeff)
        task={'schema_version':'1.0','action':'execute','summary':name,
              'user_message':'Provjeri točnost bilance ponovnog rušenja rekorda.',
              'assumptions':['Integrali iste putanje i Fourierove procjene izvode se zasebno.'],
              'task':{'kind':'ns_lemma','premises':premises,'conclusion':target}}
        src=out/'input.json';src.write_text(json.dumps(task))
        proc=subprocess.run([sys.executable,str(args.root/'drnas.py'),'--file',str(src),'--out',
                             str(out/'state'),'--seconds','90'],capture_output=True,text=True,check=True,timeout=140)
        node=json.loads(proc.stdout)['ns_lemma']
        assert node['outcome']==('IMPLICATION_PROVED' if valid else 'IMPLICATION_REFUTED')
        cert=node['checked_claim']['certificate']
        checks.audit(premises,target,cert)
        (out/'certificate.json').write_text(json.dumps(cert,indent=2)+'\n')
        result[name]={k:node[k] for k in ('outcome','iterations')}
    count=0
    for A,x,c in itertools.product(range(9),range(9),range(-8,9)):
        a=F(A,3);v=F(x,5);w=F(c,8)*a
        assert w*v-v*v == w*w/4-(v-w/2)**2
        assert w*v-v*v <= max(F(0),w)**2/4 <= a*a/4
        count+=1
    (args.out/'summary.json').write_text(json.dumps({'core':result,'rational_square_cases':count},indent=2)+'\n')


if __name__=='__main__':
    main()
