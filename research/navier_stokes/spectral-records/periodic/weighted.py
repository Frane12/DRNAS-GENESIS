"""Ordinary and exponentially weighted transfer at moving and frozen cuts."""
import numpy as np
from analysis_flux import P, write
from scipy.integrate import simpson
import csv
def main():
 rows = []
 rec = list(csv.DictReader((P/'records.csv').open()))
 for f in sorted(P.glob('hold*.npz')):
  a=np.load(f)
  nu=float(a['nu'])
  k2=np.arange(a['e'].shape[1]); k=np.sqrt(k2)
  sel=[r for r in rec if r['run']==f.stem and float(r['eps'])==.25]
  assert len(sel)==3
  cuts=[float(r['K']) for r in sel]
  ids=[0,*np.flatnonzero(a['hit'])]
  for i,(l,h) in enumerate(zip(ids,ids[1:])):
   q=slice(l,h+1);t=a['t'][q];T=t[-1]-t[0];y=2*(a['e'][q]@k2)
   for label,K in [('moving',cuts[i]),('fixed2',cuts[1]),('fixed3',cuts[2])]:
    mask=np.clip((k/K-1)*4,0,1)
    E=a['e'][q]@mask;F=a['p'][q]@mask;D=2*nu*(a['e'][q]@(k2*mask))
    w=np.exp(-2*nu*K**2*(t[-1]-t))
    def integ(x):return simpson(x,x=t)
    J=K*integ(F); L=K*integ(D); G=K*(E[-1]-E[0])
    A=K*integ(F*w);H=K*integ((D-2*nu*K**2*E)*w); B=K*(E[-1]-w[0]*E[0])
    assert abs(A-H-B)<1e-6 and abs(J-L-G)<1e-6
    assert H>=-1e-11 and B>=G-1e-11
    if label=='moving':
     assert abs(float(sel[i]['weighted'])-G)<1e-10
    rows.append(dict(run=f.stem,block=i+1,cut=label,K=K,t0=t[0],t1=t[-1],duration=T,
        J=J,L=L,G=G,mean_J=J/T,mean_L=L/T,mean_G=G/T,initial_weight=w[0],
        A=A,H=H,B=B,weighted_error=A-H-B,ordinary_error=J-L-G,
        raw_flux=J/K,raw_loss=L/K,raw_gain=G/K,weighted_flux=A/K,
        weighted_clock=K**.5*integ(w*y**1.5)/nu**2,exposure=2*nu*K**2*T,
        averaging_ratio=A/J if J else None))
 print('Grid, change in J, additional loss, net decrease and fraction from loss')
 for f in sorted(P.glob('hold*.npz')):
  _,rt,ru=[r for r in rows if r['run']==f.stem and r['cut']=='moving']
  deltaL=ru['L']-rt['L']; deltaG=rt['G']-ru['G']
  print(f.stem,ru['J']-rt['J'],deltaL,deltaG,deltaL/deltaG)
 print('Largest absolute exponential budget residual',max(abs(r['weighted_error']) for r in rows))
 write('weighted',rows)
if __name__=='__main__':main()
