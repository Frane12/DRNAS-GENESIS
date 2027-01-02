"""Finite arbitrary rectangular normalized Fourier input with an explicit input gate.
Usage: python3 arbitrary_input.py field.npz --finite --nu .01 --T .1 --cap 20 --K0 3,3,3.
NPZ: uhat complex (3,2Kx+1,2Ky+1,2Kz+1) ordered negative to positive frequencies.
"""
import argparse,json,numpy as np
from adaptive3 import grid,run,embed
from initial_gate import gate
def main():
 p=argparse.ArgumentParser();p.add_argument('input');p.add_argument('--finite',action='store_true');p.add_argument('--nu',type=float,required=True);p.add_argument('--T',type=float,required=True);p.add_argument('--cap',type=int,default=20);p.add_argument('--dt',type=float,default=.025);p.add_argument('--K0',default='3,3,3');p.add_argument('--out',default='arbitrary_result.json');args=p.parse_args()
 x=np.load(args.input);a=np.asarray(x['uhat'],complex)
 if a.ndim!=4 or a.shape[0]!=3 or any(n%2!=1 for n in a.shape[1:]):raise ValueError('bad centered Fourier array shape')
 K=tuple((n-1)//2 for n in a.shape[1:]);k=np.array(np.broadcast_arrays(*[np.arange(-j,j+1).reshape([1]*i+[-1]+[1]*(2-i)) for i,j in enumerate(K)]))
 conjerr=float(np.max(abs(a-np.conj(a[:,::-1,::-1,::-1]))));diverr=float(np.max(abs(np.sum(a*k,axis=0))));norm=max(float(np.max(abs(a))),1e-30)
 if conjerr>1e-10*norm or diverr>1e-10*norm*max(max(K),1):raise ValueError('input not declared real solenoidal; projection must be explicit')
 k0=tuple(map(int,args.K0.split(',')));assert len(k0)==3
 initial=gate(a,K,k0,complete=args.finite,cap=args.cap)
 if initial['status'].startswith('UNKNOWN'):
  res=dict(status=initial['status'],input_gate=initial)
 else:
  nK=tuple(initial['needed_K'])
  if any(k>args.cap for k in nK):res=dict(status='UNKNOWN_LIMIT',input_gate=initial)
  else:
   # retain all original nonzero input modes exactly when shrinking/expanding
   b=np.zeros((3,*[2*k+1 for k in nK]),complex)
   both=[min(k,l) for k,l in zip(K,nK)]
   b[(slice(None),)+tuple(slice(n-r,n+r+1) for n,r in zip(nK,both))]=a[(slice(None),)+tuple(slice(n-r,n+r+1) for n,r in zip(K,both))]
   res,_=run(b,nK,args.T,args.nu,cap=args.cap,dt=args.dt);res['input_gate']=initial
 json.dump(res,open(args.out,'w'),indent=2);print(res['status'])
if __name__=='__main__':main()
