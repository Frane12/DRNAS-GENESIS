"""Artifact-only lightweight independent structural sign replay on all 12574 original unresolved display coordinates.
No new complete polynomial product computation, no empirical sign use."""
import json,sys,subprocess,hashlib,zipfile,io,collections
from pathlib import Path
from fractions import Fraction as F
sys.set_int_max_str_digits(0)
ROOT=Path(__file__).parent
manifest=json.loads((ROOT/'core512_exact_moment_degree_gate_pinned.json').read_text())
mom={}
for x in manifest['artifacts']['artifacts']:
    raw=subprocess.check_output(['gh','api','/repos/Frane12/DRNAS-GENESIS/actions/artifacts/%s/zip'%x['id']])
    assert 'sha256:'+hashlib.sha256(raw).hexdigest()==x['digest']
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        d=json.loads(z.read(next(n for n in z.namelist() if n.endswith('.json'))))
    for f in d['rows']:
        assert f['field_sha'] not in mom
        mom[f['field_sha']]=f
assert len(mom)==512
comp=json.load(open(sys.argv[1]));rows=[];counts=collections.Counter()
def classify(k,nu,M):
    l,leaf=k.split('.',1)
    if nu==0 and leaf not in ('centered_stretching_variance','physical_directional'):
        return 'EXACT_ZERO','explicit viscosity factor'
    if leaf=='centered_stretching_variance':
        if M['V']==0:return 'EXACT_ZERO','exact residual norm zero'
        if l=='QKsp' and M['rho2']==1:return 'EXACT_ZERO','mean rho=1 and norm2 rho=1 -> rho constant, b-B=0'
    if leaf=='physical_directional':
        return ('PROVEN_POS','mean h=nu A/Z>0') if nu>0 else (('EXACT_ZERO','exact H0=0') if M['H0']==0 else ('PROVEN_POS','exact H0>0'))
    if leaf=='mixed_div_FJ':
        if M['divF2']==0:return 'EXACT_ZERO','exact divFJ norm zero'
        if l=='QKsp' and M['rho2']==1:return 'EXACT_ZERO','constant density b-B=0'
    if leaf=='mixed_gradient_q':
        return ('EXACT_ZERO','exact mixed moment zero') if M['mixed']==0 else (('PROVEN_POS','positive scalar weight and positive rational mixed moment') if M['mixed']>0 else ('PROVEN_NEG','positive scalar weight and negative rational mixed moment'))
    if leaf=='Fisher_strain' and M['dr2']==0:return 'EXACT_ZERO','rho gradient exactly zero'
    if leaf=='weighted_vorticity_Hessian':
        assert M['Bv']>0
        return 'PROVEN_NEG','b+B>=B>=log17>0 and nonzero Hessomega moment'
    if leaf=='Fisher_Hessian':
        return ('EXACT_ZERO','constant rho') if M['dr2']==0 else ('PROVEN_NEG','periodic Hessian log r Poincare strict')
    if leaf=='density_gradient_cross' and (M['dr2']==0 or M['gdens2']==0):return 'EXACT_ZERO','one actual gradient identically zero by exact norm'
    if leaf=='density_log_gradient':
        return ('EXACT_ZERO','exact nonnegative moment d|grad rho|²=0') if M['ddr2']==0 else ('PROVEN_POS','exact nonnegative moment d|grad rho|²>0')
    if leaf=='density_square':
        assert M['d2']>0
        return 'PROVEN_NEG','exact d² moment strictly positive'
    if leaf=='Fisher_viscous_total' and M['dr2']==0:return 'PROVEN_NEG','V2,V3,V4=0; V1,V5<0'
    return 'UNRESOLVED','no strict proof from this lightweight moment path'
for row in comp['rows']:
    m=mom[row['field_sha']];M={k:F(v) for k,v in m['exact_moments'].items()}
    assert M['Z']>0 and M['A']>0
    nu=F(str(row['nu']));r=[]
    for k,s in row['signs'].items():
        if s=='unresolved':
            v,e=classify(k,nu,M);counts[v]+=1;r.append(dict(coordinate=k,classification=v,evidence=e))
    rows.append(dict(field_sha=row['field_sha'],id=m['id'],nu=str(nu),original_unresolved=r))
assert len(rows)==2560 and sum(counts.values())==12574
print('EXACT_MOMENT_STRUCTURAL_REPLAY',dict(counts))
Path(sys.argv[2]).write_text(json.dumps(dict(counts=dict(counts),rows=rows,scope='artifact-only exact moment structural signs; no empirical proof'),indent=2))
