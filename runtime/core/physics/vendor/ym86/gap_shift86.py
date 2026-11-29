"""Exact spectral shift demonstration, restricted finite-dimensional control models."""
import sympy as s,json
from pathlib import Path
# Rational orthogonal conjugation, spectrum known by construction.
Q=s.Matrix([[s.Rational(3,5),-s.Rational(4,5),0],[s.Rational(4,5),s.Rational(3,5),0],[0,0,1]])
assert Q.T*Q==s.eye(3)
z=s.symbols('z')
rows=[]
for gap in [s.Rational(1,1000),s.Rational(1,2),s.Integer(2)]:
 D=s.diag(0,gap,gap+3);H=Q*D*Q.T
 for shift in [-10**120,-1,0,1,10**120]:
  A=H+shift*s.eye(3)
  assert s.expand(A.charpoly(z).as_expr()-(z-shift)*(z-shift-gap)*(z-shift-gap-3))==0
  E=sorted(A.eigenvals());assert E[1]-E[0]==gap
  rows.append({'gap':str(gap),'shift':str(shift),'ground_energy':str(E[0]),'gap_after_shift':str(E[1]-E[0])})
Path('gap_shift86.json').write_text(json.dumps(rows,indent=2)+'\n');print('exact spectral shifts',len(rows),'passed')
