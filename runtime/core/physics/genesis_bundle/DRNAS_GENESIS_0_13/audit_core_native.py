"""Independent CORE evidence audit. Never invokes the solver or trusts its receipt."""
import hashlib, json, subprocess, sys, tempfile
from pathlib import Path
CORE=Path(__file__).resolve().parents[3]
CODES={-1:'COUNTEREXAMPLE',10:'SAT',20:'UNSAT',30:('PROVED','THEOREM_APPLIED'),31:'PROVED'}

def project(t,c):
    from nhc import digest
    if set(t)-{'source_text','mode'} or not isinstance(t.get('source_text'),str):raise ValueError('core task schema')
    if len(t['source_text'].encode())>1_000_000 or not t['source_text'].strip():raise ValueError('core source size')
    if t.get('mode','default') not in ('default','memory','no-share','freedom','regional','regional2','regional3','regional4','regional5','rup-hall'):raise ValueError('mode')
    if set(c)!={'task_sha256','status','exit_code','evidence'}:raise ValueError('core proof schema')
    if c['task_sha256']!=digest(t) or type(c['exit_code']) is not int or c['exit_code'] not in CODES:raise ValueError('binding/code')
    expected=CODES[c['exit_code']]
    if c['status'] not in (expected if isinstance(expected,tuple) else (expected,)):raise ValueError('claim')
    if not isinstance(c['evidence'],str) or not 0<len(c['evidence'].encode())<=2_000_000:raise ValueError('evidence')
    return {k:c[k] for k in ('task_sha256','status','exit_code','evidence')}

def verify(t,c):
    c=project(t,c)
    if t.get('mode')=='rup-hall':
        if c['exit_code']!=20:return False
        sys.path.insert(0,str(CORE))
        from nhc import strict_json
        from integration.rup_hall_audit import verify as check_hall
        return check_hall(t['source_text'].encode(),strict_json(c['evidence']))
    if c['exit_code']==-1:
        from core_counterexample import verify as check_witness
        return check_witness(t,c)
    with tempfile.TemporaryDirectory() as tmp:
        p=Path(tmp);src=p/'input.txt';cert=p/'proof.cert';src.write_bytes(t['source_text'].encode());cert.write_text(c['evidence'])
        if c['exit_code']==30:cmd=[sys.executable,str(CORE/'operator_verify.py'),str(src),str(cert)]
        elif c['exit_code']==31:cmd=[sys.executable,str(CORE/'symbolic_verify.py'),str(src),str(cert)]
        else:cmd=[sys.executable,str(CORE/'verify.py'),str(src),str(cert),str(c['exit_code']),'--seconds','15']
        r=subprocess.run(cmd,capture_output=True,timeout=18)
        from nhc import strict_json
        return r.returncode==0 and strict_json(r.stdout).get('status')==c['status']
