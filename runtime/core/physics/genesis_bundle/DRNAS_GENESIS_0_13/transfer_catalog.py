"""Additional held-out-from-pilot goals; hand-authored after the revision was fixed.
Not an independent prospective or blinded benchmark. No search-code changes here.
"""
import json,hashlib
from pathlib import Path
import sympy as S
from catalog_engine import Catalog,derive
c=Catalog(); cases=[
('period_wavelength','period','lambda_w wave_v','waves','periodic_wave monochromatic_wave','lambda_w/wave_v'),
('photon_angular_frequency','photon_E','hbar omega','quantum waves','single_photon planck_definition periodic_wave','hbar*omega'),
('alpha_h','alpha','echarge eps0 hplanck c','quantum','low_energy_si_definition planck_definition','echarge**2/(2*eps0*hplanck*c)'),
('molar_amount_density','n_mol','rho volume mass_molar','mechanics chemistry','uniform_density molar_mass_definition','rho*volume/mass_molar'),
('gravity_force_from_potential','Fgrav','m grav_phi r','gravity','newtonian_spherical_exterior','-m*grav_phi/r'),
('gas_particle_mass','particle_n','m mass_molar N_A','chemistry','molar_mass_definition particle_count_definition','m*N_A/mass_molar')]
rows=[]
for name,target,known,domains,conditions,want in cases:
 p=dict(target=target,known=known.split(),domains=domains.split(),assumptions=conditions.split());r=derive(c,p,budget=2500,seconds=4);ok=r['status']=='DERIVED' and r.get('audit')=='VERIFIED' and S.simplify(S.sympify(r['expression'],locals=c.symbols)-c.parse(want)[0])==0 and sum(st['op']=='law' for st in r['steps'])>=2;rows.append(dict(name=name,task=p,expected=want,ok=bool(ok),result=r));print(name,ok,r['status'],r.get('expression'),r['work'])
Path('transfer_results_0_4.json').write_text(json.dumps(dict(scope='additional hand-authored goals after revision; no independent blind claim',passed=sum(r['ok'] for r in rows),total=len(rows),source_sha256={p:hashlib.sha256(Path(p).read_bytes()).hexdigest() for p in ['catalog_engine.py','catalog.json','transfer_catalog.py']},cases=rows),ensure_ascii=False,indent=2)+'\n')
