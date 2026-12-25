"""All-generated-mode degree4 exact polynomial center and residual upper norms."""
from event_residual_pade import *
def main():
 u,_,_,_=shape((0,-1,1,-1),1);nu=F(1,46750)
 a,_,_=jets(u,nu,5)
 ceil=lambda x:(x.numerator+x.denominator-1)//x.denominator
 for j,U in enumerate(a[:5]):
  w=[sum(sum(abs(i) for i in k)**m*sum(abs(z) for w in v for z in w) for k,v in U.items()) for m in range(5)]
  print('A4_NORMS',json.dumps(portable(dict(j=j,weighted=w,ceil=[ceil(x) for x in w],radius=max(sum(abs(i) for i in k) for k in U)))),flush=True)
 for n in range(4,9):print('R4_NORMS',json.dumps(portable(residual(a,nu,4,n))),flush=True)
if __name__=='__main__':main()
