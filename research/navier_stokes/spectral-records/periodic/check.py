"""Audit signed flow decomposition and constants. Run after analysis_flux.py."""
from analysis_flux import *
from fractions import Fraction as R
C4=R(8,27)**2*R(16,27)/64 # A^4 * pi^4
assert C4==R(16,19683)
assert 1/(192*C4)==R(81,32)**2
assert R(3)/(1+R(5,4)+R(5,4)**2)==R(48,61)
def main():
 rows=[]
 for f in sorted(P.glob('hold*_split.csv')):
  run=f.name.split('_split')[0]
  s=np.loadtxt(f,delimiter=',',skiprows=1)
  g=np.loadtxt(P/(run+'_donor.csv'),delimiter=',',skiprows=1)
  assert np.max(abs(s[:,0]-g[:,0]))<1e-10
  budgeterr=float(np.max(abs(s[:,4]-g[:,1]-g[:,2])))
  assert budgeterr<2e-10
  t=s[:,0];post=simpson(np.column_stack((s[:,2:],g[:,1:])),x=t,axis=0)
  V,F,L,H,C,A,B=post
  error=s[-1,1]-s[0,1]+V-F
  assert abs(A+B+H+C-F)<1e-10 and abs(error)<1e-6
  rows.append(dict(run=run,t0=t[0],t1=t[-1],E_start=s[0,1],E_end=s[-1,1],gain=s[-1,1]-s[0,1],
     net=F,loss=V,low=L,direct=A,via=B,high_without_low=H,inside=C,low_share=L/F,
     direct_share=A/F,via_share=B/F,upper_share=H/F,inside_share=C/F,peak_residual=budgeterr,
     energy_residual=error,direct_min=np.min(g[:,1]),direct_max=np.max(g[:,1]),via_min=np.min(g[:,2])))
  print(run,'shares',np.array([A,B,H,C])/F,'residuals',budgeterr,error)
 write('channels',rows)
if __name__=='__main__':main()
