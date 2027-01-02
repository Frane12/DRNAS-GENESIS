"""Independent 4K+1 padded continuum cubic-source check at selected K5 nodes.
Velocity-only replays follow exactly same accepted sample/record boundaries.
"""
import numpy as np,json,sys
from scipy import fft
from pathlib import Path
src=Path(sys.argv[1]);d=json.load(open(src));N=d['N'];dt=d['dt'];K=(N-1)//3;nu=d['nu']
root=Path(__file__).resolve().parent
# Load definitions above main from k5_history.py, replacing argv for same mesh only.
argv=sys.argv;sys.argv=['k5_history.py',str(N),str(dt),'/tmp/unused_audit.json']
prefix=(root/'k5_history.py').read_text().split('q,S=makeq(u);old=')[0]
ns={ '__file__':str(root/'k5_history.py') };exec(compile(prefix,'k5_history.py','exec'),ns);sys.argv=argv
u=ns['u'];real=ns['real'];hat=ns['hat'];ustate=ns['ustate'];makeq=ns['makeq'];pass_rhs=ns['pass_rhs'];pressure_fields=ns['pressure_fields'];ustep=ns['ustep'];curl=ns['curl'];k2=ns['k2'];k=ns['k']; M=fft.next_fast_len(4*K+1,real=True);axes=(-3,-2,-1)
ks=np.arange(-K,K+1);j=np.arange(K+1);idxN=np.ix_(ks%N,ks%N,j);idxM=np.ix_(ks%M,ks%M,j)
kp=np.array(np.broadcast_arrays(np.rint(fft.fftfreq(M)*M)[:,None,None],np.rint(fft.fftfreq(M)*M)[None,:,None],np.arange(M//2+1)[None,None,:]))
def pad(a):
 b=np.zeros((*a.shape[:-3],M,M,M//2+1),complex);b[...,idxM[0],idxM[1],idxM[2]]=a[...,idxN[0],idxN[1],idxN[2]]*(M/N)**3;return b
def back(a):
 b=np.zeros((*a.shape[:-3],N,N,N//2+1),complex);b[...,idxN[0],idxN[1],idxN[2]]=a[...,idxM[0],idxM[1],idxM[2]]*(N/M)**3;return b
def pr(a):return fft.irfftn(a,s=(M,)*3,axes=axes)
def ph(a):return fft.rfftn(a,axes=axes)
def norm(a):return np.sqrt(np.mean(real(a)**2))
t=0;out=[]
for x in d['rows']:
 tt=x['t']
 while t<tt-1e-10:
  h=min(dt,tt-t);u=ustep(u,h);t+=h
 if not (x['event'] or abs(tt-.475)<1e-8 or abs(tt-.4)<1e-8 or abs(tt-.25)<1e-8):continue
 v,w,ud=ustate(u);q,S,qd,A=makeq(u,ud)
 c,_=pressure_fields(q,S)
 exact=qd-pass_rhs(q,v)+2*hat(c)
 sh=pad(hat(S));wh=pad(curl(u));Sp=pr(sh);wp=pr(wh)
 P=np.einsum('i...,ij...,j...->...',wp,Sp,wp);tr=np.einsum('ij...,jk...,ki...->...',Sp,Sp,Sp)
 ds=sum(np.sum(pr(1j*kp[i]*sh)**2,axis=(0,1)) for i in range(3));dw=sum(np.sum(pr(1j*kp[i]*wh)**2,axis=0) for i in range(3))
 f=back(ph(-2*tr-1.5*P-2*nu*ds+nu*dw))
 z=ns['zval'](u);row=dict(t=t,pad=M,relative_padded_projection_defect=norm(exact-f)/norm(exact),unpadded_combined_defect=x['forcing_defect_relative'],Z_replay_error=z-x['Z'])
 out.append(row);print(N,row,flush=True)
Path(sys.argv[2]).write_text(json.dumps(out,indent=2))
