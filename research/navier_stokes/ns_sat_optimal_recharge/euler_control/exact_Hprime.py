import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parent.parent))
from quadratic_jet import *
from euler_control import KS,X
for nu in [Q(0),Q(1),Q(2),Q(3),Q(1,20),Q(67,116700)]:
 d=jet(KS,X,nu);assert d['Hprime']==94316-2332*nu+12060*nu**2
 print(json.dumps(dict(nu=str(nu),Hprime=str(d['Hprime']),verdict='PASS'),separators=(',',':')))
