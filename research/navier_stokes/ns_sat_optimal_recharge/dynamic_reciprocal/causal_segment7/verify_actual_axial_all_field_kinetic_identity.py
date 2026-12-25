import json,sys
from pathlib import Path
x=json.loads(Path(sys.argv[1]).read_text())
if isinstance(x,dict): x=x['lanes']
for lane in x:
 for r in lane['rows']:
  U,V=r['r'],r['s'];g=V-U;M=U+V
  dh=lambda x: abs(x)**2*(2*abs(x)+3)/(abs(x)+1)**2
  d=dh(V)-dh(U);Ph=(dh(V)+dh(U))/2
  DA=2*U*r['pressureU']+2*V*r['pressureV'];G=r['Ce']+Ph-g*d/(2*M)
  co=3.25*g*d/(2*M)*DA;re=-3.25*g*r['Fp']*G
  assert U>0 and V>U and G>=r['Ce']-1e-12
  assert abs(co+re-r['rawPressure'])<1e-11
  print(lane['name'],r['t'],DA,G,co,re,co/r['rho']**3,re/r['rho']**3)
