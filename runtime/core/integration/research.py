"""Explicit original-program adapters. Research completion never certifies a theorem."""
import json,time,os
from pathlib import Path
from .runtime import CORE,Budget,execute,sha,safe_path
from .vault import materialize

def modules():return json.loads((Path(__file__).with_name('modules.json')).read_text())
def lookup(key):
    matches=[m for m in modules() if m['id']==key or m['archive_name']==key]
    if len(matches)!=1:raise ValueError('use exact module id from list')
    return matches[0]
def run(key,work,budget):
    m=lookup(key);work=Path(work);work.mkdir(parents=True,exist_ok=True)
    r={'module':m['id'],'archive_sha256':m['archive_sha256'],'status':'UNKNOWN','physical_validation':False,'verified_claims':[],
       'nhc':{'state':'NO_GENERAL_RESEARCH_VERIFIER'},'nemesis':{'state':'NO_GENERAL_RESEARCH_CHALLENGE'},'stages':[],'execution_kind':m['plan']['execution_kind'] if m['plan'] else 'SOURCE_COLLECTION'}
    if not m['plan']:r['research_state']='NO_EXECUTABLE_PLAN';return r
    try:
        tree=materialize_core(work/'source',budget) if m.get('origin')=='CORE' else materialize(m['archive_name'],work/'source',budget);cwd=safe_path(tree,m['plan']['cwd']);before={str(p.relative_to(tree)):(p.stat().st_mtime_ns,sha(p)) for p in tree.rglob('*') if p.is_file()}
        # Required products are removed only when explicitly declared by a reviewed adapter.
        for product in m['plan'].get('products',[]):safe_path(cwd,product).unlink(missing_ok=True)
        for i,step in enumerate(m['plan']['steps']):
            argv=[str(tree/'vendor/atlas30') if a=='@atlas' else a for a in step['argv']]
            st=execute(argv,cwd,budget,work/f'stage_{i:02}.log',safe_path(cwd,step['stdin']) if step.get('stdin') else None,safe_path(cwd,step['stdout']) if step.get('stdout') else None)
            r['stages'].append(st)
            if st['returncode']:r['research_state']='STAGE_FAILED';break
        else:r['research_state']='COMPLETED'
        products=[]
        for p in tree.rglob('*'):
            budget.left()
            if not p.is_file() or p.is_symlink():continue
            rel=str(p.relative_to(tree));old=before.get(rel)
            if old is None or p.stat().st_mtime_ns!=old[0]:
                products.append({'path':rel,'sha256':sha(p),'bytes':p.stat().st_size,'changed_bytes':old is None or sha(p)!=old[1]})
        r['fresh_products']=products;r['retained_inputs']='Original archived inputs are present; prior outputs are never NHC evidence.'
        if r['research_state']=='COMPLETED' and any(not safe_path(cwd,p).is_file() for p in m['plan'].get('products',[])):r['research_state']='MISSING_PRODUCT'
    except TimeoutError:r['research_state']='TIMEOUT'
    except Exception as e:r['research_state']='ERROR';r['diagnostic']=str(e)
    (work/'research_receipt.json').write_text(json.dumps(r,indent=2,ensure_ascii=False));return r


def materialize_core(destination,budget):
    import shutil
    dest=Path(destination);dest.mkdir(parents=True,exist_ok=False)
    # A fresh CORE tree prevents test outputs contaminating the installed source.
    for p in CORE.rglob('*'):
        rel=p.relative_to(CORE)
        if rel.parts[0] in ('physics','integration','results','validation') or '__pycache__' in rel.parts:continue
        if p.is_file() and not p.is_symlink():
            budget.left();q=dest/rel;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(p,q)
    return dest
