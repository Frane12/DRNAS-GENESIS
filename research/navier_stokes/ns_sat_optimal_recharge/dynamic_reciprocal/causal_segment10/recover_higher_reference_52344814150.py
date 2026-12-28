import csv,json,hashlib,math
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
Z0=1348.250064;nu=1e-8
def sha(x):return hashlib.sha256(x).hexdigest()
def integ(a,method='simpson'):
    t=np.array([x['t'] for x in a]); lm=np.log(np.array([x['M'] for x in a])/Z0)
    q=simpson if method=='simpson' else np.trapezoid
    def v(k):return float(q([x['w']*x[k] for x in a],x=t))
    B=float((simpson if method=='simpson' and all(np.diff(lm)>0) else np.trapezoid)([x['record_coefficient'] for x in a],x=lm))
    P=v('P'); D=v('D3h'); Gal=v('GalCorr'); adv=v('full_qN_pressure_def');vis=v('nu_q_D_def')
    ds=a[-1]['w']*a[-1]['S_h']-a[0]['w']*a[0]['S_h']; L=math.log1p(math.log(a[-1]['M']/Z0))
    expected=ds+D-Gal-adv-vis
    return dict(P=P,B_mem=B,Rsharp=P-B,D3h=D,D3all=v('D3all'),D3_gt_2h=v('D3_gt_2h'),GalCorr=Gal,adv_def=adv,visc_def=vis,B_rate=float(q([x['conditional_memory_rate'] for x in a],x=t)),independent_IBP=v('Pibp'),expected=expected,closure=P-B-expected,ratio=(P-B)/L if L>0 else None)
lanes={}
for name,path in [('primary',Path('.')),('half',Path('half')),('spatial',Path('spatial'))]:
    hist=list(csv.DictReader(open(path/'history_native.csv'))); rows=json.load(open(path/'pressure_full.json')); ck=np.load(path/'checkpoint.npz')
    t=np.array([float(x['t']) for x in hist]);z=np.array([float(x['Z']) for x in hist]);a=np.array([float(x['A']) for x in hist]);U=np.array([float(x['U']) for x in hist]);times=[r['t'] for r in rows]
    assert all(np.diff(t)>0) and all(np.diff(times)>0)
    actual=sha(np.ascontiguousarray(ck['u']).view(np.uint8)); assert actual==str(ck['sha'])==hist[-1]['sha']==rows[-1]['sha']; assert float(ck['t'])==t[-1]==times[-1]
    assert all(hist[r['i']]['sha']==r['sha'] and abs(float(hist[r['i']]['t'])-r['t'])<1e-13 for r in rows)
    f=integ(rows); c=rows[::2]; c=c if c[-1]['t']==rows[-1]['t'] else c+[rows[-1]];co=integ(c); tr=integ(rows,'trap')
    err=max(abs(f[k]-co[k])/max(1,abs(f[k])) for k in ('P','B_mem','Rsharp','D3h','GalCorr'))
    clock=float(np.trapezoid(z,x=t)); ratio=(U[0]-U[-1])/(2*nu); b=clock*float(a.max())**.75/z[0]**1.25; b0=clock*a[0]**.75/z[0]**1.25
    pre=[]
    for h in (.01,.02,.03,.04,.05,t[-1]):
        if h>t[-1]+1e-13:continue
        rr=[r for r in rows if r['t']<=h+1e-13]
        if len(rr)<3:continue
        x=rr[-1];val=integ(rr);pre.append(dict(t=x['t'],Z=x['Z'],P_instant=x['P'],wP=x['w']*x['P'],memory_rate=x['conditional_memory_rate'],instant_net=x['w']*x['P']-x['conditional_memory_rate'],S_h=x['S_h'],D3h_instant=x['D3h'],**val))
    lanes[name]=dict(last_t=t[-1],history=len(hist),samples=len(rows),checkpoint_sha=actual,history_sha=sha((path/'history_native.csv').read_bytes()),pressure_sha=sha((path/'pressure_full.json').read_bytes()),initial_Z=float(z[0]),Z=float(z[-1]),A=float(a[-1]),Amax=float(a.max()),U=float(U[-1]),E=clock,energy_clock=ratio,b=b,b0=b0,tail_sampled=max(float(x['tail']) for x in hist),fine=f,coarse=co,trap=tr,nested_error=err,closure_relative=abs(f['closure'])/max(1,abs(f['expected'])),pre=pre,min_net=min(r['w']*r['P']-r['conditional_memory_rate'] for r in rows),max_net=max(r['w']*r['P']-r['conditional_memory_rate'] for r in rows),positive_net_nodes=sum(r['w']*r['P']>r['conditional_memory_rate'] for r in rows),minP=min(r['P'] for r in rows),maxP=max(r['P'] for r in rows))
    print(name, json.dumps(lanes[name],default=lambda x:x.item()))
# compare only shared pressure times, strictly matching t; NOT field norms
p=json.load(open('pressure_full.json')); 
for n in ('half','spatial'):
    q=json.load(open(n+'/pressure_full.json')); qmap={round(x['t'],10):x for x in q}; pairs=[(x,qmap[round(x['t'],10)]) for x in p if round(x['t'],10) in qmap]
    pa=[x for x,y in pairs];qa=[y for x,y in pairs];fp,fq=integ(pa),integ(qa)
    out=dict(n=len(pairs),end=pa[-1]['t'],Rprimary=fp['Rsharp'],Rcomparison=fq['Rsharp'],signed_relative=max(abs(fp[k]-fq[k])/max(1,abs(fp[k])) for k in ('P','B_mem','Rsharp','D3h','GalCorr')),max_moment_relative=max(abs(x[k]-y[k])/max(1,abs(x[k])) for x,y in pairs for k in ('U','Z','A','P','S_h','D3h')))
    print('COMPARE',n,out);lanes[n]['common']=out
json.dump(lanes,open('recovery.json','w'),indent=2,default=lambda x:x.item())
