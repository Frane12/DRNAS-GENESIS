"""Shared monotonic budget and process-group cancellation."""
import hashlib,json,math,os,signal,subprocess,sys,time
from pathlib import Path
CORE=Path(__file__).resolve().parents[1]
INSTALLATION=CORE.parent
INTEGRATION_VERSION=(INSTALLATION/'INTEGRATION_VERSION').read_text().strip()
GENESIS=CORE/'physics/genesis_bundle/DRNAS_GENESIS_0_13'
VAULT=CORE/'physics/ym_vault'

def canonical(x):return json.dumps(x,sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False)
def digest(x):return hashlib.sha256(canonical(x).encode()).hexdigest()
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
class Budget:
    def __init__(self,seconds):
        if type(seconds) not in (int,float) or not math.isfinite(seconds) or not 0<seconds<=86400:raise ValueError('invalid budget')
        self.start=time.monotonic();self.deadline=self.start+seconds
    def left(self):
        left=self.deadline-time.monotonic()
        if left<=0:raise TimeoutError('shared deadline exhausted')
        return left
    def child(self,seconds):
        sub=Budget(min(seconds,self.left()))
        sub.deadline=min(sub.deadline,self.deadline)
        return sub

def execute(argv,cwd,budget,log,stdin=None,stdout=None):
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',NUMEXPR_NUM_THREADS='1',MPLBACKEND='Agg',PYTHONHASHSEED='0')
    env.pop('PYTHONOPTIMIZE',None) # historical audits use assert
    argv=[sys.executable if a=='@python' else str(a) for a in argv]
    start=time.monotonic();log=Path(log);log.parent.mkdir(parents=True,exist_ok=True)
    with open(log,'wb') as lg:
        fin=open(stdin,'rb') if stdin else None
        fout=open(stdout,'wb') if stdout else lg
        try:
            p=subprocess.Popen(argv,cwd=cwd,env=env,stdin=fin or subprocess.DEVNULL,stdout=fout,stderr=lg,start_new_session=True)
            try:rc=p.wait(timeout=budget.left())
            except (subprocess.TimeoutExpired,TimeoutError):
                try:os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:pass
                p.wait();raise TimeoutError('process group exceeded shared deadline')
        finally:
            if fin:fin.close()
            if stdout:fout.close()
    return {'argv':argv,'returncode':rc,'seconds':time.monotonic()-start,'log':log.name}

def safe_path(root,relative):
    if not isinstance(relative,str) or not relative or '\\' in relative:raise ValueError('invalid path')
    p=Path(relative)
    if p.is_absolute() or '..' in p.parts:raise ValueError('path escape')
    out=Path(root)/p
    if not out.resolve().is_relative_to(Path(root).resolve()):raise ValueError('path escape')
    return out
