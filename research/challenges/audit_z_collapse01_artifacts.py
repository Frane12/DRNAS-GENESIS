#!/usr/bin/env python3
"""Independent input/model/RUP replay of PR272 run 47557443371. No NS claim."""
import collections, hashlib, itertools, json, sys, zipfile
from pathlib import Path

def require(ok, label):
    if not ok: raise ValueError(label)

def sha(b): return hashlib.sha256(b).hexdigest()

def open_verified(path, expected):
    require(sha(Path(path).read_bytes()) == expected, 'ZIP SHA256')
    z = zipfile.ZipFile(path)
    require(z.testzip() is None, 'ZIP CRC')
    return z

def model_ok(clauses, n, lits):
    return len(lits)==n and {abs(v) for v in lits}==set(range(1,n+1)) and all(any(v in lits for v in cl) for cl in clauses)

def rup_replay(clauses, evidence, n):
    # This pinned proof contains only RUP additions, no RAT/deletions.
    occ=collections.defaultdict(list); sizes=[]; data=[]; units=[]
    def add(cl):
        require(len(set(cl))==len(cl) and all(0<abs(v)<=n for v in cl), 'clause literals')
        i=len(data); data.append(cl); sizes.append(len(cl))
        if len(cl)==1: units.append(cl[0])
        for v in cl: occ[v].append(i)
    for cl in clauses: add(cl)
    def rup(cl):
        todo=collections.deque([-v for v in cl]+units); assigned=set(); counts={}; sat=set()
        if 0 in sizes: return True
        while todo:
            v=todo.popleft()
            if -v in assigned: return True
            if v in assigned: continue
            assigned.add(v)
            sat.update(occ[v])
            for i in occ[-v]:
                if i in sat: continue
                k=counts.get(i,sizes[i])-1; counts[i]=k
                if k==0: return True
                if k==1:
                    q=next((x for x in data[i] if -x not in assigned),None)
                    if q is None: return True
                    todo.append(q)
        return False
    last=None; steps=0
    for line in evidence.splitlines():
        parts=line.split()
        require(parts and parts[-1]=='0' and parts[0]!='d', 'RUP-only format')
        cl=tuple(map(int,parts[:-1])); require(rup(cl),f'RUP step {steps}')
        add(cl); last=cl; steps+=1
    require(last==(), 'no terminal empty clause')
    return steps

def main(native_path,exact_path):
    z=open_verified(native_path,'3e2760cafd8b18c429e3a7252d37c3b97fa840da41393f9b1a436a5e32d7cf8e')
    ze=open_verified(exact_path,'26687bb08658ff0dec62eded6f194f780984ecb1d8a3704f26f9e668b77791f5')
    out={}
    for tag in ('growth','capped'):
        p=next(n for n in z.namelist() if n.startswith('native-'+tag+'/') and n.endswith('/proof.json'))
        proof=json.loads(z.read(p)); claim=proof['verified_claims'][0]; cert=claim['certificate']; b=z.read(f'z-collapse01/{tag}.cnf'); src=b.decode(); task=z.read(p.replace('proof.json','task.json'))
        require(b==ze.read(f'z-collapse01/{tag}.cnf'),'artifact input match')
        require(src==json.loads(task)['source_text']==json.loads(z.read(f'z-collapse01/{tag}.json'))['task']['source_text'],'original source match')
        require(sha(task)==cert['task_sha256'],'task hash')
        require(sha(json.dumps(cert,sort_keys=True,separators=(',',':'),ensure_ascii=False).encode())==claim['certificate_sha256'],'certificate hash')
        require(proof['status']=='PASS','NHC verdict')
        head,*lines=src.splitlines(); n,m=map(int,head.split()[2:]); require(all(l.split()[-1]=='0' for l in lines),'DIMACS format')
        clauses=[tuple(map(int,l.split()[:-1])) for l in lines]; require(len(clauses)==m and n==273,'DIMACS counts')
        expected=[]
        for g in (range(1,14),range(14,274)):
            expected.append(tuple(g)); expected.extend((-a,-b) for a,b in itertools.combinations(g,2))
        for a,k in enumerate(range(4,17),1):
            for s_var,s in enumerate(range(1,261),14):
                if not(s>8+2*k*k and tag=='growth'): expected.append((-a,-s_var))
        require(clauses==expected,'independently rebuilt original CNF')
        info={'input_sha256':sha(b),'variables':n,'clauses':m}
        if tag=='growth':
            require(cert['status']=='SAT','claim type')
            parts=cert['evidence'].split(); require(parts[0]=='v' and parts[-1]=='0','model format')
            lits=set(map(int,parts[1:-1])); require(model_ok(clauses,n,lits),'SAT model')
            selected=sorted(v for v in lits if v>0); require(len(selected)==2,'one hot')
            tampered=(lits-{selected[0]})|{-selected[0]}; require(not model_ok(clauses,n,tampered),'flipped model accepted')
            info.update(status='SAT',selected=selected,tamper_model_rejected=True)
        else:
            require(cert['status']=='UNSAT','claim type')
            steps=rup_replay(clauses,cert['evidence'],n); require(steps==186,'step count')
            try: rup_replay(clauses,'\n'.join(cert['evidence'].splitlines()[:-1]),n)
            except ValueError as ex: require(str(ex)=='no terminal empty clause','unexpected negative control')
            else: raise ValueError('truncated proof accepted')
            info.update(status='UNSAT',rup_additions=steps,tamper_truncation_rejected=True)
        out[tag]=info
    print(json.dumps({'status':'PASS','run':47557443371,'sha':'a1e750dc55f637724ac8ad3f77cca8b60e7af7de','queries':out,'scope':'finite original CNF only; independent of CORE/NHC checker; no continuum inference','universal_regularity':'UNKNOWN'}))

if __name__=='__main__': main(*sys.argv[1:])
