"""Meaningful soundness controls for the new adapter boundary, not performance claims."""
import copy,json,random,subprocess,sys,tempfile,time
from pathlib import Path
import audit,kernels,lab
ROOT=Path(__file__).resolve().parent
checks=[]
def check(name,condition):
    if not condition:raise AssertionError(name)
    checks.append(name)
with tempfile.TemporaryDirectory() as d:
    work=Path(d);r=kernels.lorentz({},work);r['certificate']['accepted']=['0'];check('reject_false_lorentz_certificate',not audit.check({'kind':'lorentz'},r,work)['accepted'])
    r=kernels.dirac({},work);r['certificate']['words'][1]=r['certificate']['words'][0];check('reject_duplicate_clifford_generator',not audit.check({'kind':'dirac'},r,work)['accepted'])
    r=kernels.bell({},work);(work/'bell.op').write_text('p op psd 1\n-1\n');check('reject_tampered_operator_bridge',not audit.check({'kind':'bell'},r,work)['accepted'])
    spec={'kind':'schwarzschild','epsilon':'1'};r=kernels.schwarzschild(spec,work);r['certificate']['vacuum']=True;check('reject_deformed_metric_as_vacuum',not audit.check(spec,r,work)['accepted'])
    spec={'kind':'identifiability','matrix':[[1,1],[2,2]],'measurement_menu':[[1,0]]};r=kernels.identifiability(spec,work);check('rank_positive_control',audit.check(spec,r,work)['accepted']);r['certificate']['rank']=2;check('reject_false_full_rank',not audit.check(spec,r,work)['accepted'])
    spec={'kind':'infer','train':[[0,0],[1,1],[2,4]],'holdout':[[3,9]],'max_degree':3};r=kernels.infer(spec,work);r['certificate']['holdout_residuals']=['1'];check('reject_false_holdout_error',not audit.check(spec,r,work)['accepted'])
    spec={'kind':'dimensions','names':['m'],'dimensions':[[1,0,0]],'target':[0,1,0]};r=kernels.dimensions(spec,work);check('impossible_dimension_recognized',not r['certificate']['possible'] and audit.check(spec,r,work)['accepted'])
    # Fresh signed coefficients, train distinct from identity verification controls.
    rng=random.Random(27112026)
    for i in range(48):
        a=rng.randint(1,9);b=rng.randint(-9,9);wrong=i%2
        sq={'pow':[{'add':[{'mul':[a,'x']},b]},2]}
        rhs={'add':[{'mul':[a*a,{'pow':['x',2]}]},{'mul':[2*a*b,'x']},b*b+wrong]}
        spec={'kind':'hypothesis','variables':['x'],'domains':{'x':[-20,20]},'lhs':sq,'rhs':rhs,'seed':i}
        r=kernels.hypothesis(spec,work);check('identity_or_witness_'+str(i),r['status']==('COUNTEREXAMPLE_IN_MODEL' if wrong else 'EXACT_CONDITIONAL') and audit.check(spec,r,work)['accepted'])
        if wrong:
            bad=copy.deepcopy(r);bad['certificate']['witness']['residual']='0';check('reject_false_witness_'+str(i),not audit.check(spec,bad,work)['accepted'])
    # Invalid/overlapping input must not silently become scientific evidence.
    try:kernels.infer({'train':[[0,1]],'holdout':[[0,1]]},work);passed=False
    except ValueError:passed=True
    check('reject_overlap',passed)
    try:kernels.dimensions({'names':['m'],'dimensions':[['__import__']], 'target':[1]},work);passed=False
    except ValueError:passed=True
    check('reject_noninteger_dimension_input',passed)
    try:kernels.expression({'call':['x']},{'x':1});passed=False
    except ValueError:passed=True
    check('reject_unregistered_expression_operation',passed)
    start=time.monotonic()
    try:lab.bounded([sys.executable,'-c','while True: pass'],work,.15);passed=False
    except TimeoutError:passed=True
    check('external_timeout',passed and time.monotonic()-start<3)
    # A negative native PSD request cannot be promoted as a verified positive result.
    core=ROOT.parent;src=work/'negative.op';src.write_text('p op psd 2\n1 0\n0 -1\n')
    p=subprocess.run([sys.executable,str(core/'run.py'),str(src),str(work/'negative.cert'),'--seconds','1'],capture_output=True,text=True,timeout=7)
    value=json.loads(p.stdout);check('native_negative_psd_not_proved',value['status']!='PROVED')
result={'checks':len(checks),'passed':len(checks),'names':checks,'scope':'software boundary soundness and rational-identity controls; not a blind physics benchmark'}
(ROOT/'evidence/integration_tests.json').write_text(json.dumps(result,indent=2));print(json.dumps(result))
