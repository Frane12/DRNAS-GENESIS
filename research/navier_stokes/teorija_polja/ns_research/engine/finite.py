"""DRNAS SAT16 and CORE share the exact same, source-audited finite search."""
from fractions import Fraction as Q
import subprocess
import sys
import json
from common import require, save, read, V, sha
import DRNAS_SAT1_Horn_Prototype as horn
from DRNAS_SAT13_Fast_UP import UnitPropagation
from sat16_path_volume import LocalPathCounter

def encode(p,q):
    # The two complementary selectors of each group represent a single bit.
    # BDD 0 uses the bit, BDD 1 its complement. Thus no selector is shared.
    size=len(p)
    require(1<=size<=256 and len(q)==size,'finite search size')
    w=max(1,(size-1).bit_length())
    cnf=[]
    for i in range(w):
        a,b=2*i+1,2*i+2
        cnf.extend([(a,b),(-a,-b)])
    n=2*w
    for side,truth in enumerate((p,q)):
        vals=list(truth)+[False]*((1<<w)-size)
        if all(vals):
            continue
        if not any(vals):
            n+=1
            cnf.extend([(n,),(-n,)])
            continue
        yes,no=n+1,n+2
        n+=2
        cnf.extend([(yes,),(-no,)])
        cache={}
        def build(lvl,block):
            nonlocal n
            if all(block): return yes
            if not any(block): return no
            key=(lvl,tuple(block))
            if key not in cache:
                x=2*lvl+1+side
                mid=len(block)//2
                lo,hi=build(lvl+1,block[:mid]),build(lvl+1,block[mid:])
                if side: lo,hi=hi,lo
                n+=1
                cnf.extend([(-n,x,lo),(-n,-x,hi)])
                cache[key]=n
            return cache[key]
        cnf.append((build(0,vals),))
    return n,cnf,w

def source(n,cs):
    return 'p cnf %s %s\n'%(n,len(cs))+''.join(' '.join(map(str,row))+' 0\n' for row in cs)

def semantics(n,cs,w,p,q):
    groups,gvars=horn.extract_groups(cs)
    require(len(groups)==w and horn.horn_remainder_check(cs,gvars),'not grouped Horn')
    counter=LocalPathCounter(n,cs,groups)
    counts=counter.counts({})
    for j,c in enumerate(counts):
        require(counter.audit_bruteforce(j)==c,'BDD path count')
    up=UnitPropagation(n,cs)
    expected=[]
    for i in range(1<<w):
        fixed={}
        for j in range(w):
            t=1 if (i>>(w-j-1))&1 else -1
            fixed[2*j+1],fixed[2*j+2]=t,-t
        fail,_,_=up.propagate([k*v for k,v in fixed.items()])
        ok=horn.horn_complete(n,cs,fixed) is not None
        target=i<len(p) and p[i] and q[i]
        require(ok==target and fail!=ok,'BDD to original predicates mismatch')
        if ok: expected.append(i)
    h=horn.solve(n,cs,max_candidates=1<<w)
    require((h['status']=='SAT_VERIFIED')==bool(expected),'Horn disagreement')
    return dict(local_BDD_counts=counts,DRNAS_SAT=h['status'],indices=expected,assignments=1<<w)

def query(folder,name,p,q,meaning,replay=False):
    path=folder/(name+'.cnf')
    cert=folder/(name+'.cert')
    n,cs,w=encode(p,q)
    if not replay: path.write_text(source(n,cs))
    require(path.read_text()==source(n,cs),'source changed')
    n,cs=horn.read_dimacs(path)
    audit=semantics(n,cs,w,p,q)
    status='SAT' if audit['indices'] else 'UNSAT'
    if not replay:
        proc=subprocess.run([sys.executable,V/'core/run.py',path,cert,'--seconds','4',
                        '--audit-seconds','4'],capture_output=True,text=True,timeout=12,check=True)
        ans=json.loads(proc.stdout)
        require(ans['status']==status,'CORE unresolved or disagreement '+str(ans))
        save(folder/(name+'.core.json'),ans)
    else:
        ans=read(folder/(name+'.core.json'))
        require(ans['status']==status,'untrusted CORE result')
    proof=subprocess.run([sys.executable,V/'core/verify.py',path,cert,
                 '10' if status=='SAT' else '20','--seconds','4'],
                 capture_output=True,text=True,timeout=6,check=True)
    evidence=json.loads(proof.stdout)
    require(evidence['status']==status,'independent evidence rejected')
    chosen=None
    if status=='SAT':
        lits=set(map(int,cert.read_text().split()[1:]))
        chosen=sum((2*j+1 in lits)<<(w-j-1) for j in range(w))
        require(chosen in audit['indices'],'wrong decoded index')
    result=dict(name=name,meaning=meaning,scope='FINITE_CATALOG_ONLY',rows=len(p),
                selected=chosen,core=evidence,cnf_sha256=sha(path),cert_sha256=sha(cert),**audit)
    if not replay: save(folder/(name+'.json'),result)
    else: require(result==read(folder/(name+'.json')),'finite result mismatch')
    return result

def select(folder,theory,cfg,replay=False):
    rows=theory['catalog']
    out=[]
    for lam in [*cfg['barriers'],'ceiling']:
        if lam=='ceiling':
            # Deliberate negative control: first integer above every finite ratio.
            val=1+int(max(Q(r['G'])/Q(r['H'])**2 for r in rows if Q(r['H'])>0))
        else:
            val=lam
        out.append(query(folder,'lambda_'+str(lam),[Q(r['H'])>0 for r in rows],
            [Q(r['G'])>val*Q(r['H'])**2 for r in rows],
            f'H>0 and G>{val} H^2 in exact catalog',replay))
    require(out[-1]['core']['status']=='UNSAT','negative control failed')
    bal=query(folder,'balance',[Q(r['Y'])==0 for r in rows],[Q(r['Ydot'])>0 for r in rows],
              'Y=0 and Ydot>0',replay)
    out.append(bal)
    require(bal['selected'] is not None,'no crossing')
    return out,rows[bal['selected']]

def samples(folder,rows,cutoff,replay=False):
    return query(folder,'sampled',[r['H']>1e-10 and r['G']>4*r['H']**2+1e-10 for r in rows],
        [not r['warning'] and r['bands'][str(cutoff)]['active']
         and r['bands'][str(cutoff)]['netZ']>1e-10 for r in rows],
        f'sampled H>0, Htau>0 and active netZ above K={cutoff} positive, within cutoffs',replay)
