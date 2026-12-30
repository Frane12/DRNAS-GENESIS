"""Fast checks on the delivered results. Run in returns/, with asserts enabled."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from reference import changes

if not __debug__: raise RuntimeError('Assertions are required')
def doc(name):return json.loads(Path(name+'.json').read_text())
def close(a,b,tol=1.e-10):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)
a=doc('panel')
assert len(a)==42 and len(set((s['name'],s['case']) for s in a))==42
for r in a:
    src=Path('data')/r['case']
    def read(tag):
        return pd.read_csv(src/(r['name']+'_'+tag+'.csv.gz'))
    q=read('series')
    p=read('pressure')
    fine=read('padded')
    close([q.t.iloc[-1],p.t.iloc[-1],fine.t.iloc[-1]],r['T'])
    close(q.P-q.D,q.Y)
    close(q.Pp-q.Dp,q.Yp)
    close(sum(q['Y'+str(i)] for i in range(7)),q.Y)
    close(sum(q['F'+str(i)] for i in range(7)),0)
    close(p.stretch+p.iso+p.aniso+p.viscP+p.cutP-p.Dp,p.Yp)
    close(p.local_rate,p.move+p.transport+p.pressure+p.diffusion+p.dissipation+p.core_cut)
    close(p.local_derivative-p.local_rate,p.mask_quad_error)
    close(sum(r['integrated_core'].values())+r['errors']['local'],r['core_terminal']-r['core_initial'])
    close(r['H0']+sum(r['signed_channels'].values()),r['Hend']+r['J']+r['errors']['B_dense_defect']+r['errors']['channel_time_defect'])
    for j in ('2','4'):
        close(p['LL'+j]+p['LH_HL'+j]+p['HH'+j],p.P)
    for k in ('Y','Yp','F1','Y1'):
        close([v['estimate'] for v in changes(q.t,q[k])],[v['estimate'] for v in r['events'][k]])
    if r['name']=='abc':
        close(q.Z,q.Z.iloc[0]*np.exp(-2*r['nu']*q.t))
        assert max(q.B2)<1e-20
    if r['name']=='plane':
        assert max(abs(q.P))<1.e-11 and max(q.Y)<0
    if r['name']=='s0':
        close(q.Zh,q.Zh.iloc[0]*np.exp(-2*r['nu']*q.t))
        assert len(r['records'])==2
    if r['name']=='near':
        assert q.F1.min()>.049 and q.Y1.min()>0 and q.Z.max()>q.Z.iloc[0]+1e-8
        assert [x['to'] for x in r['events']['Y']]==[1,-1] and r['no_prior_donor']
    if r['name']=='tuned':
        assert q.Y.iloc[-1]>0 and len(r['events']['Y'])==1  # recorded forecast FAIL
    if r['name']=='nemM':
        assert q.Y.iloc[1:].max()<0<q.Yhigh.iloc[1:].min()
    if r['name'] in ('nemP','nemM','pair','phase'):
        from fractions import Fraction
        exact=doc('exact')[r['name']]
        for key in ('E','Z','P','D','Y','Yp','F1'):
            close(float(Fraction(exact[key])),q[key].iloc[0])
for tag in ('base','half','96'):
    r=doc('reference')[tag]
    assert len(r['hits'])==2
    assert r['events']['F1'][0]['estimate']<r['events']['Y1'][0]['estimate']<r['hits'][1]['hermite']<r['events']['Yp'][0]['estimate']
    assert r['phi_le_1']==0
    assert r['high16']['self_net']<0<r['high16']['all_net']
    close(r['H0']+sum(r['channels'].values())-r['J']-r['Hend'],r['B_identity_defect'])
    for j in r['joint']:close(j['A_R']-j['C']-j['J_M']-j['excess'],j['gap'])
for r in doc('refinement'):
    q=pd.read_csv('data/'+r['name']+str(r['n'])+'_dt01.csv.gz')
    close(q.Y.iloc[-1],r['end'][0])
    assert len(r['events']['F1'])==(2 if r['name']=='s24' else 1)
for r in doc('matched'):
    for tag in ('64_1','96_1','96_2','128_1'):
        s=r[tag]
        close(s['LL']+s['mixed']+s['HH']-s['DH'],s['net'])
        if r['t']>0: assert s['self_net']<0<s['net']
print('PASS: 42 histories, four refinements, signed channels and endpoints, analytic controls, three archives, matched fields. Forecast FAIL retained.')
