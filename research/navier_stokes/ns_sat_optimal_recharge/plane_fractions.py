
"""Exact energy fraction in wavevector plane ky=kz and normal polarization."""
from optimal_recharge import *
from expanded_exact import CANDIDATES
for i,c in enumerate(CANDIDATES):
    u=field(c['ks'],c['x']);U=sum(cvnorm(v) for v in u.values());plane={k:v for k,v in u.items() if k[1]==k[2]};Up=sum(cvnorm(v) for v in plane.values());N=sum((dot(v[0],(0,1,-1))**2+dot(v[1],(0,1,-1))**2)/2 for v in plane.values())
    print(json.dumps(dict(id=i,n=len(c['ks']),plane_fraction=str(Up/U),normal_fraction_total=str(N/U),normal_fraction_plane=str(N/Up),offplane_float=float(1-Up/U),inplane_float=float((Up-N)/U),normal_fraction_float=float(N/U)),separators=(',',':')))
