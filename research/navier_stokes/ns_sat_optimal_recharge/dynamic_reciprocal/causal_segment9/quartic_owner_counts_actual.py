"""Exact endpoint quartic external count and intermediate ownership, illustrative mask.
Two-high means exactly two of four external frequencies above frozen lower wave cutoff.
Intermediate low/H/far disjoint; all high-wing interactions retained in count partition.
"""
import argparse,json,hashlib
from pathlib import Path
import numpy as np
from scipy import fft
from triple_root_center_nemesis import Solver,NU,project
p=argparse.ArgumentParser();p.add_argument("--t",type=int,required=True);p.add_argument("--ta",type=int,required=True);p.add_argument("--asha",required=True);p.add_argument("--bsha",required=True);p.add_argument("--cb",type=float,required=True);a=p.parse_args()
def sha(p):
 with open(p,"rb") as h:return hashlib.file_digest(h,"sha256").hexdigest()
af=next(Path("left").rglob("*terminal.npz"));bf=next(Path("right").rglob("*terminal.npz"));assert sha(af)==a.asha and sha(bf)==a.bsha
hist=json.loads(next(Path("right").rglob("*history.json")).read_text());assert hist["source_anchor_sha"]==a.asha
with np.load(af) as z:ua=z["u"].copy();n=int(z["n"]);assert float(z["t"])==a.ta
with np.load(bf) as z:u=z["u"].copy();assert int(z["n"])==n and float(z["t"])==a.t
g=Solver(n);assert n==48
c0=1.3601691549178532;theta=1/12;beta=3/4;L0=1.;L1=4.;Kstar=4.;ratio=a.cb/c0;lo=L0*ratio**theta;hi=L1*ratio**beta;rec_lo=a.cb/2;rec_hi=4*Kstar*a.cb
L=g.mask&(g.q<lo**2);H=g.mask&(g.q>=lo**2)&(g.q<=hi**2);F=g.mask&(g.q>hi**2);assert np.all((L.astype(int)+H.astype(int)+F.astype(int))==g.mask)
Rec=g.mask&(g.q>=rec_lo)&(g.q<=rec_hi);bands=[Rec&(g.q>lo0)&(g.q<=hi0) for lo0,hi0 in ((0,1),(1,4),(4,16),(16,64),(64,256),(256,10**9))]
N=2*n;k0=np.fft.fftfreq(n,1/n).astype(int);idx=k0%N;kv=np.fft.fftfreq(N,1/N).astype(int);k=np.meshgrid(kv,kv,kv,indexing="ij",sparse=True)
def embed(x):
 out=np.zeros((3,N,N,N),complex);out[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]=x;return out
def inv(x):return fft.ifftn(x,axes=(-3,-2,-1),norm="forward",workers=1).real
def gradients(b):
 q=embed(b);return [inv(1j*k[l]*q) for l in range(3)]
def bil(x,y):
 xp=inv(embed(x));gy=gradients(y);f=-sum(xp[l]*gy[l] for l in range(3));fh=fft.fftn(f,axes=(-3,-2,-1),norm="forward",workers=1);return project(fh[:,idx[:,None,None],idx[None,:,None],idx[None,None,:]]*g.mask,g.k,g.q)
def moments(x,y):
 z=np.sum((x.conj()*y).real,axis=0);return np.array([[float(np.sum(z[b]*(g.q[b]**s))) for b in bands] for s in (0,1,2)])
def direct(u):
 # Genuine quartic C_R'(u)[N], N=P B(u,u), independent total.
 v=bil(u,u);return moments(v,v)+moments(u,bil(v,u)+bil(u,v))
def partition(u):
 ext=[u*L,u*(H|F)];B=[bil(ext[0],ext[0]),bil(ext[0],ext[1])+bil(ext[1],ext[0]),bil(ext[1],ext[1])]
 terms=np.zeros((3,3,6,5,3)) # role, λ power, receiver shell, external high count, intermediate owner
 for j in range(3):
  for m,mask in enumerate((L,H,F)):
   v=B[j]*mask
   for l,b in enumerate(B):terms[0,:,:,j+l,m]+=moments(v,b)
   for l,w in enumerate(ext):
    A=bil(v,w);D=bil(w,v)
    for i,x in enumerate(ext):
     terms[1,:,:,j+i+l,m]+=moments(x,A)
     terms[2,:,:,j+i+l,m]+=moments(x,D)
 total=terms.sum(axis=(0,3,4));check=direct(u);err=float(np.max(abs(total-check)));assert err<1e-8*max(1.,float(np.max(abs(check))))
 # HHHH external all in H and substituted intermediate in H, separate exact owner.
 uh=u*H;vh=bil(uh,uh)*H;hh=[moments(vh,bil(uh,uh)*H),moments(uh,bil(vh,uh)),moments(uh,bil(uh,vh))]
 HHHH=np.sum(hh,axis=0)
 return dict(roles=terms.tolist(),by_count_and_intermediate=terms.sum(axis=0).tolist(),total=total.tolist(),direct=check.tolist(),partition_error=err,exactly_two_high=terms[:,:,:,2,:].sum(axis=0).tolist(),HHHH=HHHH.tolist(),HHHH_roles=[x.tolist() for x in hh])
h=ua*np.exp(-NU*g.q*(a.t-a.ta));actual=partition(u);heat=partition(h);diff=np.array(actual["by_count_and_intermediate"])-np.array(heat["by_count_and_intermediate"]);U=float(np.sum(abs(u)**2))
out=dict(scope="Exact native endpoint quartic partition by external count above frozen lower threshold and intermediate L/H/far owner, full receiving R fixed; evaluated floating. All external >upper retained in full count; true illustrative HHHH separately restricts all external+intermediate within H. Same frozen cutoff actual and heat; endpoint only, not actual R3 or time integral.",ta=a.ta,t=a.t,source_sha=[a.asha,a.bsha],owner=dict(Kstar=Kstar,wavenumber=[lo,hi],receiver_lambda=[rec_lo,rec_hi],mode_counts=[int(x.sum()) for x in (L,H,F)],nonrecord_illustrative=True),axes=["moment_power_0_1_2","receiver_band","external_high_count_0_to4","intermediate_L_H_F"],actual=actual,heat=heat,higher_Q_difference=diff.tolist(),higher_exactly_two_high=diff[:,:,2,:].tolist(),HHHH_higher_difference=(np.array(actual["HHHH"])-np.array(heat["HHHH"])).tolist(),normalized_actual_same_U=(np.array(actual["by_count_and_intermediate"])/U).tolist(),normalized_higher_same_U=(diff/U).tolist())
Path("quartic_owner_counts.json").write_text(json.dumps(out,indent=2));print("QUARTIC_OWNER_COUNTS",json.dumps(dict(t=a.t,owner=out["owner"],actual_error=actual["partition_error"],heat_error=heat["partition_error"],exactly_two_high_actual=actual["exactly_two_high"],exactly_two_high_heat=heat["exactly_two_high"],higher_exactly_two_high=out["higher_exactly_two_high"],HHHH_actual=actual["HHHH"],HHHH_heat=heat["HHHH"],HHHH_higher=out["HHHH_higher_difference"],actual_total=actual["total"],heat_total=heat["total"])),flush=True)
