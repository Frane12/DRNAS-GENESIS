"""Verify the record-only balance after the analytical running-maximum reduction."""
import argparse
import importlib.util
import json
from pathlib import Path
import subprocess
import sys

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("core",type=Path);p.add_argument("checker",type=Path);p.add_argument("output",type=Path)
args=p.parse_args()
spec=importlib.util.spec_from_file_location('return_checks',args.checker)
checks=importlib.util.module_from_spec(spec);spec.loader.exec_module(checks)
row=checks.row
# Uniform positive scale lambda absorbs the units of D and inverse enstrophy.
# x=lambda*(1/Z0-1/H), e=lambda*B*integral_on_records Z; J is divided by lambda.
rows=[row({"p":1,"a":-1,"i":-1}),
      row({"i":2,"d":-1,"j":-1}),
      row({"d":1,"x":2,"e":-2})]+[row({name:-1}) for name in ('p','a','i','d','j','x','e','other')]
cases=[("record_only",row(dict(p=2,x=2,a=-2,e=-2,j=-1)),True),
       ("allow_arbitrary_off_record_cost",row(dict(p=2,a=-2,e=-2,j=-1)),True),
       ("omit_record_surplus",row(dict(p=2,a=-2,e=-2)),False)]
args.output.mkdir(exist_ok=True,parents=True)
summary={}
for name,goal,expect in cases:
    out=args.output/name;out.mkdir(exist_ok=True)
    task={"schema_version":"1.0","action":"execute","user_message":"Ograniči porast maksimuma samo na vremenima novog rekorda.",
          "summary":name,"assumptions":["Pravila za derivaciju maksimuma i PDE ocjene dokazane su odvojeno."],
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
