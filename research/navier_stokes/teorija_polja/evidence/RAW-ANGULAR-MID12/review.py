"""Conservative review of frozen numerical evidence; never a PDE admission tool."""
import json, math, sys
from pathlib import Path

def screen(execution, metric, threshold=.001):
    if execution != 'success': return 'EXECUTION_NOT_SUCCESS'
    if metric is None or isinstance(metric,bool) or not isinstance(metric,(int,float)) or not math.isfinite(metric) or not 0<=metric<=1:
        return 'TAIL_UNKNOWN'
    return 'SAMPLED_TAIL_PASS' if metric<threshold else 'SAMPLED_TAIL_FAIL'

def review(d):
    b=[dict(zip(d['bridge05_columns'],r)) for r in d['bridge05']]
    c=[dict(zip(d['concentration01_columns'],r)) for r in d['concentration01']]
    assert len({r['job'] for r in b+c})==16
    B={r['tag']:r for r in b}; x,y=B['local64'],B['local96']
    assert x['signed_log_source_integral']>0>y['signed_log_source_integral']
    a=d['adversarial'];p=d['bridge04'];q=d['near38']
    def rel(x,y):return abs(x-y)/abs(y)
    out=dict(bridge05_jobs=len(b),bridge05_samples=len(b)*d['bridge05_samples_per_job'],bridge05_cut_samples=len(b)*d['bridge05_samples_per_job']*d['bridge05_cuts_per_sample'],bridge05_active=sum(r['active_samples'] for r in b),bridge05_negative=sum(r['negative_active_RAW_samples'] for r in b),bridge05_screen_pass=sum(screen('success',r['max_edge_Q_fraction'])=='SAMPLED_TAIL_PASS' for r in b),concentration01_jobs=len(c),concentration01_screen_pass=sum(screen('success',r['max_tail_B'])=='SAMPLED_TAIL_PASS' for r in c),local_A_relative_change=rel(x['A_final'],y['A_final']),local_E_relative_change=rel(x['E_final'],y['E_final']),bridge04_time_A_relative_change=rel(p['A_96_dt005'],p['A_96_dt0025']),bridge04_space_A_relative_change=rel(p['A_64_dt0025'],p['A_96_dt0025']),adversarial_common_gradient_difference=a['relative_gradient_common_cube'],adversarial_residual_lower=a['residual_fraction_lower_estimate'],near38_affine_proved=q['proved'],near38_affine_refuted=q['refuted'],PDE_certificate='NOT_VERIFIED',global_R3='OPEN')
    assert out['bridge05_active']==2280 and out['bridge05_negative']==13
    assert out['bridge05_screen_pass']==out['concentration01_screen_pass']==0
    assert out['bridge04_time_A_relative_change']<1e-5<out['bridge04_space_A_relative_change']
    assert a['original_conclusion']=='failure' and a['original_384_conclusion']=='success' and a['recovery_conclusion']=='success'
    assert q['proved']==q['refuted']==4
    # Negative controls for missing, invalid, boundary and failed run; a
    # screen PASS is not continuum certification.
    fixtures=[('success',None,'TAIL_UNKNOWN'),('success',float('nan'),'TAIL_UNKNOWN'),('success',True,'TAIL_UNKNOWN'),('success',-0.1,'TAIL_UNKNOWN'),('success',1.1,'TAIL_UNKNOWN'),('success',.001,'SAMPLED_TAIL_FAIL'),('success',.00099,'SAMPLED_TAIL_PASS'),('failure',.0,'EXECUTION_NOT_SUCCESS'),('skipped',None,'EXECUTION_NOT_SUCCESS')]
    for status,value,expected in fixtures:assert screen(status,value)==expected
    out['classification_fixtures']=len(fixtures)
    return out
if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).with_name('audit_records.json')
    print(json.dumps(review(json.loads(path.read_text())),indent=2))
