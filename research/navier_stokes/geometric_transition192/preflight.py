import os,json,resource,time
from scipy import fft
from lifecycle import packet
from fourier import Grid
from stream_b import diagnostics
n=int(os.getenv("PREFLIGHT_N","192")); g=Grid(n,.00265)
with fft.set_workers(2):
 h=packet(g,1)
 t=time.monotonic();g.rhs(h); rhs=time.monotonic()-t
 t=time.monotonic();a=diagnostics(g,h,0.,None,0.);signed=time.monotonic()-t
 assert abs(a['E']-.5)<1e-12 and abs(a['H']-.0068200439294115)<1e-12
 print(json.dumps(dict(n=n,padded=a['padded'],signed_seconds=signed,rhs_seconds=rhs,peak_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,initial_E=a['E'],initial_H=a['H'],mat_euler_error=a['quadrature_defect']),indent=2))
