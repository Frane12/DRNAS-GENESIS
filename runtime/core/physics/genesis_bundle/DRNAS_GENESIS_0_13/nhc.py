"""NHC 0.2: fail-closed publication gate. No generator status is trusted.
Proof verification is dispatched in a separate process. Receipts are not signatures.
"""
import hashlib, json, math, subprocess, sys, tempfile, time
from pathlib import Path
from autonomous_modules import ENGINE_SCRIPTS
ROOT=Path(__file__).resolve().parent
SUPPORTED={'structure','core_native','transform','transform_portfolio','discovery','reasoning','universal','observer','ym_dimension','ym_hamiltonian','ym_tidal','ym_su2','ym_static_mixture','invariant','noether','gauge','nonabelian','product_gauge','anomaly','spectrum','mass','rg','rg2','navier_stokes'}
SINGLE={'core_native','reasoning','universal','observer','ym_dimension','ym_hamiltonian','ym_tidal','ym_su2','ym_static_mixture','invariant','noether','gauge','nonabelian','product_gauge','anomaly','spectrum','mass','rg','rg2'}
MAX_BYTES=4_000_000
SUPPORTED.update(ENGINE_SCRIPTS)
SINGLE.update(ENGINE_SCRIPTS)

def strict_json(raw):
 def unique(pairs):
  out={}
  for k,v in pairs:
   if k in out:raise ValueError('duplicate key')
   out[k]=v
  return out
 def bad(s):raise ValueError('nonfinite number')
 obj=json.loads(raw,object_pairs_hook=unique,parse_constant=bad)
 def walk(v,depth=0):
  if depth>48:raise ValueError('depth')
  if isinstance(v,float) and not math.isfinite(v):raise ValueError('nonfinite number')
  if isinstance(v,dict):
   for x in v.values():walk(x,depth+1)
  elif isinstance(v,list):
   for x in v:walk(x,depth+1)
 walk(obj);return obj

def canonical(o):return json.dumps(o,sort_keys=True,separators=(',',':'),allow_nan=False).encode()
def digest(o):return hashlib.sha256(canonical(o)).hexdigest()

def unknown(engine,task,reason):
 return {'nhc_version':'0.2.0','engine':engine,'task_sha256':digest(task),'status':'UNKNOWN','reason':reason,'verified_claims':[],'physical_validation':False}

def candidates(engine,out):
 if not isinstance(out,dict):return []
 if engine in SINGLE:return [out]
 if engine in SUPPORTED and isinstance(out.get('certificates'),list):return out['certificates'][:128]
 return []

def assess(engine,task,certs,seconds=20):
 result=unknown(engine,task,'NO_VERIFIED_CERTIFICATE')
 if engine not in SUPPORTED:return unknown(engine,task,'NO_REGISTERED_VERIFIER')
 deadline=time.monotonic()+seconds
 rejected=0;seen=set();incomplete=0
 for c in certs:
  left=deadline-time.monotonic()
  if left<=0:incomplete+=1;break
  if not isinstance(c,dict):rejected+=1;continue
  try:
   payload=canonical({'engine':engine,'task':task,'certificate':c})
   if len(payload)>MAX_BYTES:rejected+=1;continue
   proc=subprocess.run([sys.executable,str(ROOT/'nhc_verify.py')],input=payload,capture_output=True,timeout=left)
   if proc.returncode!=0:incomplete+=1;continue
   verdict=strict_json(proc.stdout)
   if verdict=={'accepted':False}:rejected+=1;continue
   if not isinstance(verdict,dict) or verdict.get('accepted') is not True:incomplete+=1;continue
   h=digest(c)
   if h not in seen:
    seen.add(h)
    verified={'claim':verdict['claim'],'scope':verdict['scope'],'candidate_sha256':h,'certificate_sha256':digest(verdict['proof']),'verifier':verdict['verifier'],'certificate':verdict['proof']}
    if 'details' in verdict:verified['details']=verdict['details']
    result['verified_claims'].append(verified)
  except (ValueError,TypeError,KeyError,RecursionError,subprocess.TimeoutExpired,OSError):incomplete+=1
 result.update(rejected_certificates=rejected,incomplete_checks=incomplete)
 if result['verified_claims']:
  result.update(status='PASS',reason='SCOPED_CERTIFICATES_VERIFIED')
 elif incomplete:result['reason']='VERIFICATION_INCOMPLETE'
 elif rejected:result['reason']='CERTIFICATES_REJECTED'
 return result
