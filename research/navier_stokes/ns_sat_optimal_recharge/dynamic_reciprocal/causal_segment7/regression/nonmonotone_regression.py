#!/usr/bin/env python3
"""Required exact no-monotonicity regression on pinned actual CORE witness.
No external solver/fallback or floating-point sign oracle. Independently replays
the certified finite Fourier state with complete generated Leray tangent.
"""
import hashlib,importlib,json,sys,tempfile,zipfile
from pathlib import Path
from fractions import Fraction as F
HERE=Path(__file__).resolve().parent
ZIP=HERE.parent/'DRNAS-JOINT-GRADIENT-EXACT-SAT.zip'
SHA='c46f2d9835e8dfa009eea70dde1b919cb364b5eb9ec818f6767ca5a0ee279641'
assert hashlib.sha256(ZIP.read_bytes()).hexdigest()==SHA
with tempfile.TemporaryDirectory() as td, zipfile.ZipFile(ZIP) as z:
 p=Path(td)
 for name in ['direct_audit_extended.py','joint_gradient_replay.py','gradient_0_0/panel.json','gradient_0_0/growth_G_down_T_down.cert','gradient_0_0/growth_G_down_T_down.cnf','gradient_0_0/growth_G_down_T_down.solver.json']:
  q=p/name;q.parent.mkdir(parents=True,exist_ok=True);q.write_bytes(z.read(name))
 sys.path.insert(0,str(p));a=importlib.import_module('joint_gradient_replay')
 panel=json.loads((p/'gradient_0_0/panel.json').read_text())
 stem=p/'gradient_0_0/growth_G_down_T_down'
 cert=stem.with_suffix('.cert').read_text();solver=json.loads(stem.with_suffix('.solver.json').read_text());assert solver['status']=='SAT' and solver.get('certificate')=='MODEL'
 lits=[int(x) for x in cert.split() if x not in ('v','0')];model={abs(l):l>0 for l in lits};assert len(model)==12
 for line in stem.with_suffix('.cnf').read_text().splitlines():
  if not line or line[0] in ('p','c'):continue
  clause=[int(v) for v in line.split() if int(v)]
  assert any(model[abs(l)]==(l>0) for l in clause)
 amp=[2*model[2*i+1]+model[2*i+2]-1 for i in range(6)]
 assert amp==[1,1,-1,-1,1,-1],amp
 for nu in [F(0),F(1,1000),F(1,100),F(1,100000000)]:
  r=a.audit(panel['modes'],amp,nu)
  expected={'H':F(6)-420*nu,'F0':F(90781,20),'F0_prime':F(82979,45)-F(512117,15)*nu,'GB':F(212773,6),'GB_prime_half':-F(31141,6)-F(810103,6)*nu,'T_prime':-F(3168154408,10725)-F(38320,3)*nu}
  assert all(r[k]==v for k,v in expected.items()),(nu,r,expected)
  assert r['H']>0 and r['F0_prime']>0 and r['GB_prime_half']<0 and r['T_prime']<0
  print('PASS: exact nonmonotone witness nu=',nu,'F0prime=',r['F0_prime'],'GBprime/2=',r['GB_prime_half'])
# Affine tangent in nu since velocity PDE tangent is b−νa; pressure projection and B0 derivative are
# linear in the tangent at this fixed field. The pinned formulas imply strict signs for 0≤ν<1/70.
print('PASS: original actual CORE SAT model, all clauses and exact rational replay; no monotonicity assumption permitted.')
