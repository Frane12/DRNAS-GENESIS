"""Strict bounded input for source-bound affine physics research."""
import re
from fractions import Fraction as Q
NAME=re.compile(r'[A-Za-z_][A-Za-z0-9_]{0,63}\Z',re.ASCII)
RAT=re.compile(r'[+-]?[0-9]+(?:/[0-9]+)?\Z',re.ASCII)

def rat(v,limit=128):
    if type(v) not in (int,str) or len(str(v))>limit or not RAT.fullmatch(str(v)):
        raise ValueError('exact rational required')
    return str(Q(v))

def task(t):
    if type(t) is not dict or set(t)-{'rows','mode'} or 'rows' not in t:
        raise ValueError('rows and optional mode required')
    mode=t.get('mode','both')
    if mode not in ('both','contradiction','balance'):raise ValueError('unknown mode')
    rr=t['rows']
    if type(rr) is not list or not 1<=len(rr)<=128:raise ValueError('1..128 rows required')
    rows=[];names=set()
    for r in rr:
        if type(r) is not dict or set(r)!={'a','b','sense'} or r['sense'] not in ('<=','=') or type(r['a']) is not dict or len(r['a'])>128:
            raise ValueError('invalid row')
        a={}
        for k,v in r['a'].items():
            if not NAME.fullmatch(k):raise ValueError('invalid variable')
            z=rat(v)
            if Q(z):a[k]=z;names.add(k)
        rows.append({'a':a,'b':rat(r['b']),'sense':r['sense']})
    if len(names)>128:raise ValueError('too many variables')
    return rows,mode,sorted(names)

def project(t,c):
    rows,mode,names=task(t)
    status=c['status'];base={'task_sha256':c['task_sha256'],'status':status}
    def coeffs(d,allowed):
        if type(d) is not dict or not set(d)<=set(allowed):raise ValueError('invalid variables')
        return {k:rat(v,4096) for k,v in sorted(d.items())}
    if status=='AFFINE_FEASIBLE_MODEL':
        if set(c)!=set(base)|{'point'} or mode!='contradiction':raise ValueError('unexpected model')
        base['point']=coeffs(c['point'],names)
        if set(base['point'])!=set(names):raise ValueError('missing assignment')
    elif status in ('AFFINE_INCONSISTENT','AFFINE_EQUALITY_DERIVED'):
        fields={'source_sha256','weights'}|({'a','b'} if status=='AFFINE_EQUALITY_DERIVED' else set())
        if set(c)!=set(base)|fields:raise ValueError('unexpected fields')
        if status=='AFFINE_INCONSISTENT' and mode=='balance' or status=='AFFINE_EQUALITY_DERIVED' and mode=='contradiction':raise ValueError('mode mismatch')
        h=c['source_sha256']
        if type(h) is not str or not re.fullmatch('[0-9a-f]{64}',h):raise ValueError('invalid source hash')
        w=c['weights']
        if type(w) is not list or len(w)!=len(rows):raise ValueError('invalid weights')
        base.update(source_sha256=h,weights=[rat(v,4096) for v in w])
        if status=='AFFINE_EQUALITY_DERIVED':base.update(a=coeffs(c['a'],names),b=rat(c['b'],4096))
    else:raise ValueError('unregistered claim')
    return base
