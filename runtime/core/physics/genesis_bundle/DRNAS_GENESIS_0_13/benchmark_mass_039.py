"""Developmental test suite; previous grids + explicit mass matrices, mutations, CLI and memory."""
import argparse,copy,json,random,subprocess,sys,tempfile,sqlite3,time
from collections import Counter
from pathlib import Path
from fractions import Fraction
from nhc import digest,canonical,strict_json
from nhc_verify import check
from mass_engine import generate
from mass_nemesis import challenge
from spectrum_engine import generate as spectrum_generate
from audit_spectrum import verify as spectrum_verify
ROOT=Path(__file__).resolve().parent
records=[];examples={};summaries={}
def rec(group,name,ok,**meta):
    records.append(dict(group=group,name=name,ok=bool(ok),**meta))
    if not ok:print('FAIL',group,name,flush=True)
def accept(t,c):return check('mass',t,c).get('accepted') is True
def mut(t,c,name,change):
    z=copy.deepcopy(c);change(z);rec('mutation',name,not accept(t,z))
def task(s,full=False):return dict(mode='generic',spectrum_task=s,m2=-2,**{'lambda':1},require_full_mass=full)
def read(name):return json.loads((ROOT/name).read_text())
def sample(t,edges,coeffs):return {**t,'mode':'sample','require_full_mass':False,'couplings':[e+[int(y)] for e,y in zip(edges,coeffs)]}
def exact_rank(A):
    # Third route: row reduction of explicitly color-expanded Weyl mass matrix.
    A=[list(map(Fraction,row)) for row in A];r=0;n=len(A[0]) if A else 0
    for j in range(n):
        ix=next((i for i in range(r,len(A)) if A[i][j]),None)
        if ix is None:continue
        A[ix],A[r]=A[r],A[ix];a=A[r][j];A[r]=[v/a for v in A[r]]
        for i in range(r+1,len(A)):
            b=A[i][j]
            if b:A[i]=[u-b*v for u,v in zip(A[i],A[r])]
        r+=1
        if r==len(A):break
    return r

def expanded(t):
    # Build full symmetric Weyl mass matrix from component indices, not block data.
    spec=t['spectrum_task']['spectrum'];D={'s':(1,1),'l':(1,2),'c':(3,1),'q':(3,2),'cb':(3,1),'qb':(3,2)}
    comp=[(i,k,a) for i,(r,z) in enumerate(spec) for k in ((-1,1) if D[r][1]==2 else (0,)) for a in range(D[r][0])];index={x:i for i,x in enumerate(comp)};N=len(comp);M=[[0]*N for _ in range(N)]
    for i,j,k,y in t['couplings']:
        if D[spec[i][0]][1]==1:i,j=j,i
        for a in range(D[spec[i][0]][0]):
            x=index[i,k,a];z=index[j,0,a];M[x][z]=M[z][x]=y
    return M

def direct():
    archive=read('spectrum_038_direct_results.json')['examples'];rng=random.Random(39001)
    for n in ('4','5','6'):
        a=archive[n];s=a['task'];fresh=spectrum_generate(s,100000,15)
        rec('upstream_grid',n,fresh==a['certificate'] and spectrum_verify(s,fresh));counts=Counter();coverage=Counter();charged=Counter();fulls=[];full_records=[]
        for i,x in enumerate(fresh['spectra']):
            name=f'{n}/{i}';st={**s,'mode':'check','spectrum':x['fields']};t=task(st);c=generate(t);rec('generic',name,c and accept(t,c));z=c['generic_massless'];counts[z]+=1
            cov=len({j for e in x['yukawa_edges'] for j in e[:2]})==int(n);coverage[f'{cov}/{z==0}']+=1
            q0=sum((3 if b['sector'][0] else 1)*(len(b['rows'])+len(b['columns'])-2*b['generic_rank']) for b in c['blocks'] if b['sector'][1]);charged[q0]+=1
            # Assign independent coefficients so each rectangular block realizes maximal rank (identity matching).
            co={tuple(e):0 for e in x['yukawa_edges']}
            for b in c['blocks']:
                for (j,k),l in zip(b['rows'],b['columns']):co[min(j,l),max(j,l),k]=1
            ts=sample(t,x['yukawa_edges'],[co[tuple(e)] for e in x['yukawa_edges']]);cs=generate(ts)
            rec('max_rank_witness',name,accept(ts,cs) and cs['sample_massless']==z and len(expanded(ts))-exact_rank(expanded(ts))==z)
            tr=sample(t,x['yukawa_edges'],[rng.randint(-3,3) for e in x['yukawa_edges']]);cr=generate(tr);M=expanded(tr)
            rec('sample_rank',name,accept(tr,cr) and cr['sample_massless']==len(M)-exact_rank(M) and cr['sample_massless']>=z)
            tf=task(st,True);w,state,_=challenge(tf)
            rec('nemesis',name,(z>0 and state=='WITNESS_CANDIDATE' and accept(tf,w) and accept(tf,generate(tf))) or (z==0 and w is None and accept(tf,generate(tf))))
            mut(t,c,name+'/massless',lambda p:p.update(generic_massless=z+1));mut(t,c,name+'/rank',lambda p:p['blocks'][0].update(generic_rank=p['blocks'][0]['generic_rank']+1));mut(t,c,name+'/nested',lambda p:p['blocks'][0].update(claim='DISCOVERED_REAL_PARTICLE'))
            mut(tr,cr,name+'/polynomial',lambda p:p['blocks'][0]['gram_polynomial'].__setitem__(0,'2'));mut(tr,cr,name+'/sample_massless',lambda p:p.update(sample_massless=p['sample_massless']+1))
            if w:mut(tf,w,name+'/witness',lambda p:p['witness'].__setitem__(3,p['witness'][3]+1))
            if z==0:fulls.append(x['fields']);full_records.append(dict(task=tr,certificate=cr))
        summaries[n]=dict(candidates=len(fresh['spectra']),generic_massless=dict(counts),coverage_vs_full=dict(coverage),charged_massless=dict(charged),full_spectra=fulls,full_samples=full_records)
    rec('analytic','expected_full_counts',[len(summaries[n]['full_spectra']) for n in ('4','5','6')]==[0,0,4]);rec('analytic','coverage_trap',summaries['6']['coverage_vs_full'].get('True/False')==10)
    sm=task(read('example_spectrum_sm.json'));ex=task(read('example_spectrum_alternative.json'));c=generate(sm);rec('analytic','SM_massless_neutrino',c['weyl_components']==15 and c['generic_massless']==1 and all(b['sector'][1]==0 or len(b['rows'])==len(b['columns']) for b in c['blocks']));examples['sm']=c
    c=generate(ex);rec('analytic','alternative_full',c['weyl_components']==24 and c['generic_massless']==0);examples['alternative']=c
    ts=read('example_mass_alternative_sample.json');c=generate(ts);rec('analytic','sample_squared_masses',accept(ts,c) and sorted(-int(b['gram_polynomial'][1]) for b in c['blocks'])==[1,4,9,16]);examples['sample']=dict(task=ts,certificate=c)
    # Repeated multiplets: 2x2 Yukawa blocks. All nonzero coefficients can still produce rank deficiency.
    fields=next(x for x in summaries['6']['full_spectra'] if x.count(['q',0])==2)
    s={**archive['6']['task'],'mode':'check','spectrum':fields};es=next(x['yukawa_edges'] for x in archive['6']['certificate']['spectra'] if x['fields']==fields)
    t=task(s);ts=sample(t,es,[1]*len(es));c=generate(ts);rec('analytic','rank_cancellation_all_nonzero',accept(ts,c) and c['generic_massless']==0 and c['sample_massless']==12 and all(b['sample_rank']==1 for b in c['blocks']));examples['rank_cancellation']=dict(task=ts,certificate=c)
    coeff=[1,2,3,5,2,3,4,7];ts=sample(t,es,coeff);c=generate(ts);rec('analytic','two_by_two_gram',accept(ts,c) and len(expanded(ts))-exact_rank(expanded(ts))==c['sample_massless']);examples['matrix_2x2']=dict(task=ts,certificate=c)
    c=generate(ex);mut(ex,c,'hash',lambda p:p.update(task_sha256='0'*64));mut(ex,c,'bool',lambda p:p.update(unbroken_dimension=True));mut(ex,c,'scalar_mass',lambda p:p.update(higgs_mass_squared=5));mut(ex,c,'vev',lambda p:p.update(vev_squared='2'));mut(ex,c,'sector',lambda p:p['blocks'][0]['sector'].__setitem__(1,0));mut(ex,c,'row',lambda p:p['blocks'][0]['rows'][0].__setitem__(1,0));mut(ex,c,'col',lambda p:p['blocks'][0]['columns'].append(0));mut(ex,c,'missing_block',lambda p:p['blocks'].pop());mut(ex,c,'top_text',lambda p:p.update(note='REAL'))
    for i,tt in enumerate([ex|{'m2':0},ex|{'lambda':0},ex|{'m2':True},ex|{'extra':0},ex|{'spectrum_task':ex['spectrum_task']|{'higgs_charge':0}},ex|{'spectrum_task':ex['spectrum_task']|{'chiral':False}},ts|{'couplings':ts['couplings'][:-1]},ts|{'couplings':ts['couplings']+[ts['couplings'][0]]},ts|{'couplings':[[0,1,1,1]]},ex|{'spectrum_task':read('example_spectrum_bad.json')} ]):
        try:ok=generate(tt) is None
        except (ValueError,TypeError):ok=True
        rec('invalid',str(i),ok)
    rec('budget','small',generate(ex,1,10) is None);rec('budget','zero_seconds',generate(ex,2000,0) is None)

def integration():
    sm=task(read('example_spectrum_sm.json'));ex=task(read('example_spectrum_alternative.json'));ts=read('example_mass_alternative_sample.json')
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td);db=tmp/'proof.sqlite';file=tmp/'task.json'
        def run(t,extra=(),mem=True):
            file.write_bytes(canonical(t));args=[sys.executable,str(ROOT/'run_all.py'),'mass',str(file),'--seconds','10','--memory-seconds','5']
            if mem:args+=['--memory',str(db)]
            p=subprocess.run(args+list(extra),capture_output=True,timeout=25);return strict_json(p.stdout)
        def good(r,claim):return r['status']=='PASS' and len(r['verified_claims'])==1 and r['verified_claims'][0]['claim']==claim and r['physical_validation'] is False
        r=run(ex);rec('dispatcher','fresh',good(r,'MASS_STRUCTURE_CERTIFIED') and r['memory']['write']=='VERIFIED');examples['fresh']=r
        r=run(ex,('--memory-only',));rec('dispatcher','replay',good(r,'MASS_STRUCTURE_CERTIFIED') and r['memory']['source']=='REPLAY')
        r=run(ex|{'m2':-3},('--memory-only',));rec('dispatcher','changed_task',r['status']=='UNKNOWN')
        r=run(ts);rec('dispatcher','sample',good(r,'MASS_SPECTRUM_CERTIFIED'));examples['sample']=r
        with sqlite3.connect(db) as con:
            p=strict_json(con.execute('SELECT payload FROM proofs WHERE engine=? AND task_hash=?',('mass',digest(ts))).fetchone()[0]);p['certificates'][0]['blocks'][0]['gram_polynomial'][0]='2';con.execute('UPDATE proofs SET payload=? WHERE engine=? AND task_hash=?',(canonical(p),'mass',digest(ts)))
        r=run(ts,('--memory-only',));rec('dispatcher','poisoned_memory',r['status']=='UNKNOWN' and not r['verified_claims'])
        r=run(ts);rec('dispatcher','repair',good(r,'MASS_SPECTRUM_CERTIFIED'))
        t=sm|{'require_full_mass':True};r=run(t);rec('dispatcher','nemesis',good(r,'FULL_MASS_OBSTRUCTED') and r['nemesis']['state']=='VERIFIED_COUNTEREXAMPLE');examples['nemesis']=r
        r=run(t,('--memory-only',));rec('dispatcher','replay_obstruction',good(r,'FULL_MASS_OBSTRUCTED'))
        r=run(t,('--nemesis-seconds','0'),mem=False);rec('dispatcher','generator_obstruction',good(r,'FULL_MASS_OBSTRUCTED'))
        bad=tmp/'bad.json';c=generate(ts);c['blocks'][0]['matrix'][0][0]+=1;bad.write_bytes(canonical(c));r=run(ts,('--audit',str(bad)));rec('dispatcher','manual_bad_audit',r['status']=='UNKNOWN')
        r=run(ex,('--budget','1'),mem=False);rec('dispatcher','low_budget',r['status']=='UNKNOWN')
        r=run(sm);rec('dispatcher','SM_scope',good(r,'MASS_STRUCTURE_CERTIFIED') and r['verified_claims'][0]['certificate']['generic_massless']==1)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--part',choices=('direct','integration'),required=True);a=p.parse_args();start=time.monotonic();globals()[a.part]();out={'passed':sum(x['ok'] for x in records),'total':len(records),'groups':dict(Counter(x['group'] for x in records)),'seconds':time.monotonic()-start,'rows':records,'examples':examples,'summaries':summaries};(ROOT/f'mass_039_{a.part}_results.json').write_text(json.dumps(out,indent=2)+'\n');print({k:v for k,v in out.items() if k not in ('rows','examples','summaries')},flush=True);sys.exit(int(out['passed']!=out['total']))
