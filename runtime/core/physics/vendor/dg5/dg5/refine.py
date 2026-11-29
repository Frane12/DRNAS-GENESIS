"""DG5 adaptive follow-up, starts from saved coarse evidence. Independent DOP853 integration.
Refines first sampled transition through an illustrative growth tolerance, not global exclusion.
"""
import json, time
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
P=Path(__file__).resolve().parent; start=time.time(); r=json.loads((P/'results.json').read_text()); rows=r['results']; st=r['settings']; ob=st['omega_b']; ou=1-ob; om=st['omega_m_ref']; B=(om-ob)/ou; a0=st['initial_a']; c=299792.458; H0=st['H0']; x0=np.log(a0); ref=None
# Independent scalar implementation of background and pressure coefficients.
def bg(nm,t,m,a,B=B):
    if nm=='affine':
        e=3*(1+t); v=B*a**(-e); return 1-B+v,e*v,t
    if nm=='Chaplygin':
        e=1+t; v=(B*a**-3)**e; A=1-B**e; F=(v+A)**(1/e); return F,3*F*v/(v+A),t*A/(v+A)
    v=B*a**-3;u=t*a**(-m);Q=3*v+m*u;return 1-B-t+v+u,Q,m*(m-3)*u/(3*Q)

def integrate(nm,t,m,ks,rtol=1e-9):
    ks=np.asarray(ks); nk=len(ks); K=(c*ks/100)**2
    def fun(x,v):
        a=np.exp(x);F,Q,s=bg(nm,t,m,a); eb=ob*a**-3; E2=eb+ou*F; fr=2-.5*(3*eb+ou*Q)/E2; db,vb,du,vu=v.reshape(4,nk); g=(1.5*eb*db+.5*ou*Q*du)/E2
        return np.array([vb,-fr*vb+g,vu,-(fr-3*s)*vu-s*K/(a*a*E2)*du+g]).ravel()
    sol=solve_ivp(fun,(x0,0),np.ones(4*nk)*a0,method='DOP853',rtol=rtol,atol=rtol*1e-3); assert sol.success
    db,vb,du,vu=sol.y[:,-1].reshape(4,nk); _,Q,s=bg(nm,t,m,1.);return ob*db+ou*Q/3*du
ref=float(integrate('affine',0,0,[.1],1e-12)[0]); k0=st['k_h_Mpc']; kd=np.geomspace(.02,.2,25); refchecks=[]
for rr in [r['max_cs_viable'],r['best_bao_viable'],next(x for x in rows if x['family']=='affine' and abs(x['t']-1e-4)<1e-14)]:
    z=integrate(rr['family'],rr['t'],rr['m'],k0,1e-11)/ref; err=float(np.max(np.abs(z-np.asarray(rr['source_ratio']))));refchecks.append({'id':rr['id'],'max_abs_error':err}); assert err<1e-7
# Select brackets using memory, with no access to a new observational test.
branches=sorted(set((x['family'],x['m'],int(np.sign(x['t']))) for x in rows if x.get('early_guard') and x['t']!=0)); out=[]; tested=0
for nm,m,sg in branches:
    rr=sorted([x for x in rows if x.get('early_guard') and x['family']==nm and x['m']==m and np.sign(x['t'])==sg],key=lambda x:abs(x['t']))
    if not rr:continue
    for cutoff in [.1,.2]:
        # Locate the first crossing in coarse samples using already recorded modes.
        j=k0.index(cutoff); vals=[max(abs(v-1) for v in x['source_ratio'][:j+1]) for x in rr]
        fails=[i for i,v in enumerate(vals) if v>.05]
        if not fails or fails[0]==0:continue
        i=fails[0];lo=abs(rr[i-1]['t']);hi=abs(rr[i]['t']);k=np.geomspace(.02,cutoff,17)
        # Check dense grid at the bracket and refine if still a valid local bracket.
        def ev(t):return float(np.max(np.abs(integrate(nm,sg*t,m,k)/ref-1)))
        vl=ev(lo);vh=ev(hi);tested+=2
        if not vl<=.05<vh:continue
        for _ in range(12):
            mid=np.sqrt(lo*hi);vm=ev(mid);tested+=1
            if vm<=.05:lo=mid;vl=vm
            else:hi=mid;vh=vm
        _,_,s=bg(nm,sg*lo,m,1.); out.append(dict(family=nm,m=m,cutoff=cutoff,pass_t=sg*lo,fail_t=sg*hi,pass_dev=vl,fail_dev=vh,cs2_today=s,speed_km_s=c*np.sqrt(s),k_grid=k.tolist()))
# Counterexample checked at the actual BAO best-fit B, not just reference B.
best=r['best_bao_all']; val=bg(best['family'],best['t'],best['m'],1,best['bao_B_profile']);
assert val[-1]<0
s=out and max((x for x in out if x['cutoff']==.2),key=lambda x:x['cs2_today']);
summary={'additional_integrations':tested,'brackets':out,'independent_solver_checks':refchecks,'best_bao_cs2_at_fitted_B':val[-1],'max_today_cs2_refined_at_kmax_02':s,'elapsed_s':time.time()-start};(P/'refinement.json').write_text(json.dumps(summary,indent=2));
print('extra',tested,'brackets',len(out),'checks',refchecks,'unstable at BAO fit',val[-1]);print('best refined',s);print('time',time.time()-start)
for cutoff in [.1,.2]:
    print('cutoff',cutoff)
    for fam in ['affine','Chaplygin','density-sum']:
        vv=[x for x in out if x['cutoff']==cutoff and x['family']==fam];print(fam,max(vv,key=lambda x:x['cs2_today']) if vv else None)
# Data-driven lesson: compare local thresholds for two k cutoffs in each branch.
lines=['# DG5 — automatsko preciziranje granice',f'Iz memorije sam odabrao {len(out)} lokalnih prijelaza i izveo {tested} dodatnih integracija, s 17 k-modova u svakoj. Neovisni DOP853 i RK4 slažu se za tri kontrolna modela do {max(x["max_abs_error"] for x in refchecks):.3g}.',f'Najbolji BAO kandidat ima c_s²/c²={val[-1]:.6g} pri stvarno prilagođenom B: gradijentna nestabilnost, ne prihvaćam ga kao adijabatski fluid. Za drugu mikrofiziku (npr. neadijabatsku) treba novi test.',f'Najveća lokalna granica danas na k≤0.2 h/Mpc u ispitanim granama: c_s²/c²={s["cs2_today"]:.6g}, c_s={s["speed_km_s"]:.1f} km/s. To je granica izabranog 5% kriterija, ne empirijski interval.']
for fam in ['affine','Chaplygin','density-sum']:
    a=max([x for x in out if x['cutoff']==.1 and x['family']==fam],key=lambda x:x['cs2_today']); b=max([x for x in out if x['cutoff']==.2 and x['family']==fam],key=lambda x:x['cs2_today']); ratio=a['cs2_today']/b['cs2_today']; lines.append(f'{fam}: povećanje k_max dvostruko smanjuje današnju granicu c_s²/c² približno {ratio:.3f} puta (u ovim granama); to je u skladu s poznatim gradijentnim članom c_s² k². Predlažem mjerenja ovisnosti rasta i lećenja o k, ne samo H(z).')
lines.append('OTVORENO: fizički mehanizam koji daje dovoljno malu brzinu zvuka, a prirodno objašnjava konstantni negativni tlak. Ne zaključujem da je pojedinačna vrsta tamnog polja stvarna. Sljedeći test: polje s Lagrangijanom P(X,φ), stabilnost i puni linearni Boltzmannov sustav; zasebna neovisna mjerenja.')
(P/'refinement_lesson.md').write_text('\n\n'.join(lines)+'\n')
