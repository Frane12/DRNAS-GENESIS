"""NHC memory firewall: persistent proof candidates, never trusted stored verdicts.
Only fresh NHC verification can confer PASS. Legacy policies are not imported.
The database is local storage, not an authenticated or adversary-proof sandbox.
"""
import sqlite3, time
from contextlib import closing
from pathlib import Path
from nhc import assess,canonical,digest,strict_json,unknown,SUPPORTED,MAX_BYTES
VERSION='1.0.0'
MAX_CERTS=128
MAX_DB_BYTES=64*1024*1024
REASONS={'NO_VERIFIED_CERTIFICATE','NO_REGISTERED_VERIFIER','VERIFICATION_INCOMPLETE','CERTIFICATES_REJECTED','GENERATOR_FAILED','GENERATOR_TIMEOUT','MEMORY_MISS','MEMORY_INVALID','MEMORY_UNAVAILABLE','MEMORY_WRITE_FAILED','SCOPED_CERTIFICATES_VERIFIED','CONFLICTING_CERTIFICATES'}

class MemoryFirewall:
 def __init__(self,path):
  self.path=Path(path)
 def _connect(self):
  if self.path.exists() and (not self.path.is_file() or self.path.stat().st_size>MAX_DB_BYTES):raise ValueError('memory size or type')
  db=sqlite3.connect(self.path,timeout=.25)
  try:
   db.execute('PRAGMA trusted_schema=OFF')
   db.execute('PRAGMA max_page_count=16384')
   db.execute('CREATE TABLE IF NOT EXISTS proofs (engine TEXT NOT NULL, task_hash TEXT NOT NULL, payload BLOB NOT NULL, PRIMARY KEY(engine, task_hash))')
   db.execute('CREATE TABLE IF NOT EXISTS attempts (engine TEXT NOT NULL, task_hash TEXT NOT NULL, reason TEXT NOT NULL, count INTEGER NOT NULL, PRIMARY KEY(engine,task_hash,reason))')
   db.commit();return db
  except Exception:db.close();raise
 def replay(self,engine,task,seconds=10):
  start=time.monotonic()
  if engine not in SUPPORTED:return unknown(engine,task,'NO_REGISTERED_VERIFIER')
  try:
   with closing(self._connect()) as db, db:
    row=db.execute('SELECT length(payload), CASE WHEN length(payload)<=? THEN payload END FROM proofs WHERE engine=? AND task_hash=?',(MAX_BYTES,engine,digest(task))).fetchone()
   if row is None:return unknown(engine,task,'MEMORY_MISS')
   if row[1] is None:raise ValueError('oversize')
   obj=strict_json(row[1]);
   if type(obj) is not dict or set(obj)!={'version','engine','task_sha256','certificates'} or obj['version']!=VERSION or obj['engine']!=engine or obj['task_sha256']!=digest(task):raise ValueError('binding')
   certs=obj['certificates']
   if type(certs) is not list or not 1<=len(certs)<=MAX_CERTS or any(type(c) is not dict for c in certs):raise ValueError('certificates')
   # Even a syntactically valid forged database cannot issue a verdict.
   verified=assess(engine,task,certs,max(0,seconds-(time.monotonic()-start)))
   if verified['status']!='PASS' or verified.get('rejected_certificates') or verified.get('incomplete_checks'):
    return unknown(engine,task,'MEMORY_INVALID' if verified.get('rejected_certificates') else 'VERIFICATION_INCOMPLETE')
   clean=[{'method':x['verifier'],'proof':x['certificate']} if engine=='transform_portfolio' else x['certificate'] for x in verified['verified_claims']]
   if canonical(clean)!=canonical(certs):return unknown(engine,task,'MEMORY_INVALID')
   return verified
  except (sqlite3.Error,OSError,ValueError,TypeError,KeyError,RecursionError):return unknown(engine,task,'MEMORY_INVALID')
 def remember(self,engine,task,receipt,seconds=10):
  """Treat even a purported receipt as untrusted; reconstruct and recheck proofs."""
  start=time.monotonic()
  if engine not in SUPPORTED:return unknown(engine,task,'NO_REGISTERED_VERIFIER')
  try:
   if type(receipt) is not dict or receipt.get('status')!='PASS' or receipt.get('engine')!=engine or receipt.get('task_sha256')!=digest(task):raise ValueError('receipt binding')
   claims=receipt['verified_claims']
   if type(claims) is not list or not 1<=len(claims)<=MAX_CERTS:raise ValueError('claims')
   certs=[]
   for item in claims:
    c=item['certificate']
    certs.append({'method':item['verifier'],'proof':c} if engine=='transform_portfolio' else c)
   verified=assess(engine,task,certs,max(0,seconds-(time.monotonic()-start)))
   # Atomic batch: don't silently promote a partially rejected batch.
   if verified['status']!='PASS' or verified.get('rejected_certificates') or verified.get('incomplete_checks'):
    return unknown(engine,task,'CERTIFICATES_REJECTED' if verified.get('rejected_certificates') else 'VERIFICATION_INCOMPLETE')
   clean=[{'method':x['verifier'],'proof':x['certificate']} if engine=='transform_portfolio' else x['certificate'] for x in verified['verified_claims']]
   blob=canonical({'version':VERSION,'engine':engine,'task_sha256':digest(task),'certificates':clean})
   if len(blob)>MAX_BYTES:raise ValueError('oversize')
   with closing(self._connect()) as db, db:
    db.execute('INSERT INTO proofs VALUES (?,?,?) ON CONFLICT(engine,task_hash) DO UPDATE SET payload=excluded.payload',(engine,digest(task),blob))
   return verified
  except (sqlite3.Error,OSError,ValueError,TypeError,KeyError,RecursionError):return unknown(engine,task,'MEMORY_WRITE_FAILED')
 def record_attempt(self,engine,task,reason):
  """Untrusted research history; only fixed reason codes, never a proof source."""
  if engine not in SUPPORTED or reason not in REASONS:return False
  try:
   with closing(self._connect()) as db, db:
    db.execute('INSERT INTO attempts VALUES (?,?,?,1) ON CONFLICT(engine,task_hash,reason) DO UPDATE SET count=min(count+1,1000000000)',(engine,digest(task),reason))
   return True
  except (sqlite3.Error,OSError,ValueError,TypeError,RecursionError):return False
