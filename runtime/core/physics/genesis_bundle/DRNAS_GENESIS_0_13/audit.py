"""Replay a GENESIS rational CLI certificate against the original input bytes."""
import hashlib,json,sys
from pathlib import Path
import sympy as s
from genesis import Relation,verify

def audit(source,certificate):
    raw=Path(source).read_bytes();data=json.loads(raw);cert=json.loads(Path(certificate).read_text())
    if cert.get('status')!='PROVED_RELATION' or cert.get('source_sha256')!=hashlib.sha256(raw).hexdigest():return False
    mod=data.get('mod',0);axes=data.get('axes',[0,1]);target=set(data['target'])|{'1'}
    def row(r):return {(f,int(t),int(x)):s.Rational(v) for f,t,x,v in r}
    def trace(t,depth=0):
        if depth>32 or not isinstance(t,list):raise ValueError('trace')
        if t[0]=='source' and len(t)==2:return tuple(t)
        if t[0]=='D' and len(t)==3 and not mod and t[1] in axes:return ('D',t[1],trace(t[2],depth+1))
        if t[0]=='cancel' and len(t)==4 and t[1][0]!='1':return ('cancel',tuple(t[1]),trace(t[2],depth+1),trace(t[3],depth+1))
        raise ValueError('invalid trace')
    result=Relation(row(cert['row']),trace(cert['trace']))
    if not result.row or any(k[0] not in target for k in result.row) or not any(k[0]!='1' for k in result.row):return False
    return verify([row(r) for r in data['rows']],result,mod)

if __name__=='__main__':
    try:ok=audit(sys.argv[1],sys.argv[2])
    except (ValueError,KeyError,IndexError,TypeError,OSError):ok=False
    print('VERIFIED' if ok else 'REJECTED');sys.exit(0 if ok else 1)
