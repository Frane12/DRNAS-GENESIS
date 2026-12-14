"""Global dependency inventory, not proof admission or a solver."""
import argparse, hashlib, json, subprocess
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
BASE = ROOT / "research/navier_stokes/teorija_polja"
def inventory(stage, communication):
    raw = (BASE / "GLOBAL_SYNTHESIS.json").read_bytes()
    m = json.loads(raw)
    nodes = {n["id"]: n for n in m["nodes"]}
    assert len(nodes) == len(m["nodes"])
    done, stack = set(), set()
    def visit(i):
        assert i in nodes and i not in stack, i
        if i in done: return
        stack.add(i)
        n = nodes[i]
        assert n["level"] in {"EGZAKTNO", "UVJETNO", "NUMERIČKI POTVRĐENO", "OTVORENO", "ODBAČENO"}
        p = (ROOT / n["source"]).resolve()
        assert p.is_relative_to(ROOT) and p.is_file(), n["source"]
        for d in n["depends"]: visit(d)
        stack.remove(i)
        done.add(i)
    for i in nodes: visit(i)
    assert all(i in nodes and nodes[i]["level"] == "OTVORENO" for i in m["priority"])
    result = {"stage":stage,"head":subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip(),
              "map_sha256":hashlib.sha256(raw).hexdigest(),"nodes":m["nodes"],"priorities":m["priority"],
              "tracked_runs":m["runs"],"proof_admission":False,"global_R3":nodes["GLOBAL_R3"]["level"]}
    if communication and communication.is_file():
        result["communication_sha256"] = hashlib.sha256(communication.read_bytes()).hexdigest()
    else: result["communication_available"] = False
    return result
if __name__ == "__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--stage",choices=["before","after"],required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--communication",type=Path)
    a=p.parse_args()
    o=inventory(a.stage,a.communication)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(o,ensure_ascii=False,indent=2)+"\n")
    print("GLOBAL_SYNTHESIS",a.stage,o["head"],len(o["nodes"]),o["global_R3"])
