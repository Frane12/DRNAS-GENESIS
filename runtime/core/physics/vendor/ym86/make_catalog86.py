import json
from pathlib import Path
cat=json.loads(Path('catalog85.json').read_text())
rules=[
('gravity','G_mu_nu+Lambda*g_mu_nu=(8*pi*G/c^4)*T_mu_nu','Einstein gravity; SI energy density','Not derivation of quantum gravity'),
('symmetry','J^T*T+T*J=0 for all six Lorentz generators','symmetric constant covariant tensor, flat orthonormal frame','Not all curved-space or boundary states Lorentz invariant'),
('vacuum','T_vac=-u*g; p=-u','Lorentz invariant homogeneous vacuum in Minkowski spacetime','Does not determine u'),
('vacuum','Lorentz invariance and trace(T)=0 imply T=0','four dimensional homogeneous rank-two stress tensor','Not a renormalization prescription or trace anomaly calculation'),
('vacuum','p_mode=u_mode/3','isotropic free massless modes with spatial momentum cutoff','Cutoff selects preferred frame; not covariantly renormalized vacuum stress'),
('casimir','u_C=P_C/3; p_x=p_y=-u_C; p_z=3*u_C','ideal parallel plates at T=0; local ideal EM stress','Not total conserved apparatus stress, not dark energy'),
('gravity','Lambda_eff=Lambda_bare+8*pi*G*u_vac/c^4','constant vacuum term proportional to metric','Only effective sum observable in this model'),
('cosmology','H^2/H0^2=Omega_m/b^3+Omega_r/b^4+Omega_Lambda_eff','spatially flat FLRW, conserved dust and radiation, b scale factor','Not fit to cosmological observations'),
('identifiability','A*v=0 -> A*(theta+d*v)=A*theta','linear forward map; d arbitrary','No ability to estimate separate parameters along null direction'),
('units','l_P=sqrt(hbar*G/c^3); u_P=c^7/(hbar*G^2)','dimension grammar from hbar,c,G','Planck scale not a vacuum-energy prediction'),
('units','u_Lambda=Lambda*c^4/(8*pi*G); Lambda*l_P^2 dimensionless','GR normalization and dimensional solve','Dimensional analysis alone does not determine numerical factor or Lambda'),
('transfer','a_match=(pi^2*hbar*c/(240*u_Lambda))^(1/4)','ideal Casimir normal pressure magnitude equal to positive reference u_Lambda','Equal magnitude does not imply common stress tensor or physical origin'),
('spectrum','H_shift=H+C*I -> Delta_shift=Delta','constant scalar shift, same Hilbert space and domain','Does not prove a positive gap or establish a gravitational vacuum energy')]
for i,(g,f,r,b) in enumerate(rules,1):cat.append(dict(id=f'YM86-{i:02d}',group=g,formula=f,requires=r,forbidden_inference=b,status='REFERENCE' if i in [1,6,8] else 'IMPLEMENTED',source='YM86 vacuum86.py / gap_shift86.py / README_YM86.md'))
Path('catalog86.json').write_text(json.dumps(cat,ensure_ascii=False,indent=2)+'\n');print('catalog',len(cat))
