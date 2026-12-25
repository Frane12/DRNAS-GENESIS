"""Exact continuous-viscosity Bernstein replay for five endpoint-proven fields."""
from positive_H_geometric_growth_core import *
def main():
 for abc,h,n in [((-1,-1,0,-1),-1,F(4,187)),((0,-1,-1,-1),-1,F(4,187)),((0,-1,1,-1),1,F(4,187)),((1,-1,0,-1),1,F(4,187)),((1,-1,1,-1),1,F(8,219))]:
  rr=[extend(metrics2(abc,h,n*v)) for v in (F(0),F(1,2),F(1))]
  q=[r['qdd'] for r in rr];qq=[q[0],2*q[1]-(q[0]+q[2])/2,q[2]]
  lo=[rr[0]['S2lo'],2*rr[1]['S2lo']-(rr[0]['S2hi']+rr[2]['S2hi'])/2,rr[2]['S2lo']]
  hi=[rr[0]['S2hi'],2*rr[1]['S2hi']-(rr[0]['S2lo']+rr[2]['S2lo'])/2,rr[2]['S2hi']]
  if h<0:assert max(qq)<0 and min(lo)>855
  else:assert min(qq)>0 and max(hi)<-3198
  print('BERN',json.dumps(portable(dict(abc=abc,h=h,nu_critical=n,q=qq,S2lo=lo,S2hi=hi))))
if __name__=='__main__':main()
