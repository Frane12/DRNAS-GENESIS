"""CORE proposal adapter. NHC audits original source and evidence separately."""
import argparse,json,subprocess,sys,tempfile,time,os
from pathlib import Path
from nhc import strict_json,digest
from audit_core_native import CORE,CODES

def generate(t,seconds):
    start=time.monotonic()
    if not isinstance(t.get('source_text'),str):return {'status':'UNKNOWN'}
    if t.get('mode')=='rup-hall':
        sys.path.insert(0,str(CORE))
        from integration.runtime import Budget
        from integration.rup_hall_search import search
        budget=Budget(seconds)
        proof=search(t['source_text'].encode(),budget.left)
        if proof is None:return {'status':'UNKNOWN'}
        return {'task_sha256':digest(t),'status':'UNSAT','exit_code':20,'evidence':json.dumps(proof)}
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp);src=p/'source';cert=p/'proof';src.write_bytes(t['source_text'].encode())
        # Use the established public CORE wrapper; NHC still independently repeats its audit.
        args=[sys.executable,str(CORE/'run.py'),str(src),str(cert),'--seconds',str(max(.01,seconds*.55)),'--audit-seconds',str(max(.01,seconds*.35)),'--mode',t.get('mode','default')]
        r=subprocess.run(args,capture_output=True,timeout=seconds)
        if r.returncode:return {'status':'UNKNOWN'}
        out=strict_json(r.stdout);code=out.get('returncode')
        if code not in CODES or out.get('status') not in ('SAT','UNSAT','PROVED','THEOREM_APPLIED') or not cert.exists():return {'status':'UNKNOWN'}
        if cert.stat().st_size>2_000_000:return {'status':'UNKNOWN'}
        return {'task_sha256':digest(t),'status':out['status'],'exit_code':code,'evidence':cert.read_text()}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('task');p.add_argument('--seconds',type=float,default=20);p.add_argument('--budget',type=int,default=2000);a=p.parse_args()
    try:r=generate(strict_json(Path(a.task).read_bytes()),a.seconds)
    except Exception:r={'status':'UNKNOWN'}
    print(json.dumps(r,allow_nan=False))
