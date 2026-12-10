"""Audit signed spatial payments using the same native solver and exact checker as RETURN-END01."""
import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('core',type=Path);p.add_argument('checker',type=Path);p.add_argument('output',type=Path)
args=p.parse_args()
spec=importlib.util.spec_from_file_location('return_checks',args.checker)
checks=importlib.util.module_from_spec(spec);spec.loader.exec_module(checks)
row=checks.row
base=[row(dict(w=1,low=-1,tail=-1,compression=1),"="),row(dict(growth=1,w=-1,vis=1),"="),
      row(dict(low=1,allowance=-1))]
base.extend(row({v:-1}) for v in ['low','tail','compression','vis','allowance'])
paid=base+[row(dict(tail=1,compression=-1,vis=-1))]
spatial=base+[row(dict(low=1,reserve=1,allowance=-1)),row(dict(reserve=-1)),
              row(dict(tail=1,compression=-1,vis=-1,reserve=-1))]
blocks=[]
for j in (1,2):
    for cost in ('angle','signed'):
        blocks.append(row({f'gain{j}':1,f'paid{j}':-1,f'{cost}{j}':-1}))
    blocks.extend(row({f'{v}{j}':-1}) for v in ('gain','paid','angle','signed'))
cases=[('signed_reserve_absorption',spatial,row(dict(growth=1,allowance=-1)),True),
       ('double_spend_reserve',spatial,row(dict(growth=1,reserve=1,allowance=-1)),False),
       ('signed_tail_absorption',paid,row(dict(growth=1,allowance=-1)),True),
       ('infer_viscosity_alone',paid,row(dict(tail=1,vis=-1)),False),
       ('uncontrolled_positive_tail',base,row(dict(growth=1,allowance=-1)),False),
       ('two_record_regions',blocks,row(dict(gain1=1,gain2=1,paid1=-1,paid2=-1,angle1=-1,signed2=-1)),True)]
args.output.mkdir(exist_ok=True,parents=True)
summary={}
for name,rows,goal,expect in cases:
    out=args.output/name;out.mkdir(exist_ok=True)
    task={"schema_version":"1.0","action":"execute","user_message":"Provjeri geometrijsku bilancu podizanja rekorda.",
          "summary":name,"assumptions":["Prostorni identiteti, procjene i derivacija rekorda izvode se odvojeno."],
          "task":{"kind":"ns_lemma","premises":rows,"conclusion":goal}}
    inp=out/"input.json";inp.write_text(json.dumps(task,indent=2))
    ans=subprocess.run([sys.executable,str(args.core/"drnas.py"),"--file",str(inp),"--out",str(out/"state"),
                        "--seconds","90"],text=True,capture_output=True,check=True,timeout=140)
    node=json.loads(ans.stdout)["ns_lemma"]
    assert node["outcome"]==("IMPLICATION_PROVED" if expect else "IMPLICATION_REFUTED")
    cert=node["checked_claim"]["certificate"];checks.audit(rows,goal,cert)
    (out/"certificate.json").write_text(json.dumps(cert,indent=2)+"\n")
    summary[name]={"outcome":node["outcome"],"iterations":node["iterations"]}
    print(name,summary[name],flush=True)
(args.output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
