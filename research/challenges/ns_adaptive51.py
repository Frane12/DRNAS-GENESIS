#!/usr/bin/env python3
"""ADAPTIVE51: trace-free joint strain and coupled norm allocation.
Research-only conditional a posteriori estimates on R3.
"""
import argparse,json,sys
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
import ns_adaptive49 as old
import ns_adaptive50 as prev
import ns_stability45 as stab
import ns_clock_certificate43 as cert
import ns_handoff46 as hand
from ns_stability45 import l1,root_table,eval_grid,signed_node_bound,DROOT

SCOPE="ADAPTIVE51_CONDITIONAL_TRACEFREE_JOINT_STRAIN_LEDGER"
NU=stab.NU
req=old.req
BASE_PREFIX=old.rates_for_prefix
BASE_FIELD=stab.field_bounds
BASE_REPLAY=prev.replay
BASE_RATE=prev.upper_rate
BASE_TEST=prev.selftest
BINS=4

# For S symmetric and trace-free, M trace-free, the joint strain
# -tr(M^T S M)-tr(M S M^T) is <= J||M||_F^2.
# In an eigenbasis of S, off-diagonal weights are s_k; on the
# diagonal trace-zero plane, the compression of -2 diag(s) has
# eigenvalues +/-sqrt(2/3 sum s_i^2). Each s_k is <= this norm.
# Thus J=min(2mu,sqrt(2/3)||S||_F) is valid pointwise.
# This is a geometric bound, not a claim that arbitrary vortices align.
def geometry_bounds(ar,ai,d,L,g):
    r=(ar.shape[1]-1)//2;m=cert.mesh(r);m2=sum(x*x for x in m)
    qhi=2*cert.PI_HI/L
    # Frobenius gradient and Hessian sup: |m|<=sum|m_i| and
    # |m tensor m|_F=|m|^2, |complex vector|<=component l1.
    G=qhi*Q(l1(ar,ai,sum(np.abs(x) for x in m)),d)
    H=qhi*qhi*Q(l1(ar,ai,m2),d)
    C,S=root_table(g);nodes={};coeff={};second={}
    for i in range(3):
        for j in range(i,3):
            sr=-m[j]*ai[i]-m[i]*ai[j]
            si=m[j]*ar[i]+m[i]*ar[j]
            coeff[i,j]=coeff[j,i]=l1(sr,si)
            second[i,j]=second[j,i]=l1(sr,si,m2)
            v,_=eval_grid(sr,si,g,C,S);nodes[i,j]=nodes[j,i]=v
    den=2*d
    row=max(sum(coeff[i,j] for j in range(3)) for i in range(3))
    row2=max(sum(second[i,j] for j in range(3)) for i in range(3))
    # Each root component error <= 1/DROOT; product error in complex
    # modulus <= (1+2/DROOT)^3-1. Bound matrix error by max row sum.
    rooterr=Q(row,den)*((1+Q(2,DROOT))**3-1)
    # Multilinear interpolation error: telescoping 1D bounds
    # h_theta^2/8 * sup |partial_jj S| summed over axes.
    inter=Q(row2,den)*(2*cert.PI_HI/g)**2/8
    node=Q(signed_node_bound(nodes),den*DROOT**3)
    global_mu=min(Q(row,den),cert.sqrt_up(Q(2,3))*G/qhi)
    mu=min(global_mu,node+rooterr+inter)*qhi
    # Symmetric strain acts on both indices of the trace-free error gradient.
    # Joint operator norm upper: sqrt(2/3)||S||_F. Interpolation/root
    # errors are in operator norm; sqrt(2/3)||E||_F <= 2||E||op.
    sq=sum(nodes[i,j]*nodes[i,j] for i in range(3) for j in range(3))
    jnode=cert.sqrt_up(Q(2*int(np.max(sq)),3*(den*DROOT**3)**2))
    joint=min(2*cert.ceil_q(mu),cert.ceil_q(qhi*(jnode+2*(rooterr+inter))))
    return dict(J=joint,mu=cert.ceil_q(mu),G=cert.ceil_q(G),H=cert.ceil_q(H),
        global_mu=cert.ceil_q(global_mu*qhi),node_mu=cert.ceil_q(node*qhi),
        grid_error=cert.ceil_q(rooterr*qhi),interpolation_error=cert.ceil_q(inter*qhi),grid=g)



def prefix(fb,a,s):
    b,R=BASE_PREFIX(fb,a,s)
    if all("J" in x for x in fb):
        b["J"]=old.restricted_bound([x["J"] for x in fb],s)
    return b,R

def upper_rate(b,R,k,y):
    # q=X1^2/y, X0^2=(1-q)y/k^2. Partition q in [0,1].
    # Keep signed strain and -nu*k^2 X1^2. On each bin use
    # rigorous outward upper coefficients and q^3 in nonlinear term.
    # Every bin rate is nondecreasing (negative linear coefficient
    # clamped to 0); max of bin-wise min of valid routes remains so.
    mu,G,H=(b[x] for x in ("mu","G","H"))
    J=min(2*mu,b.get("J",2*mu))
    req(min(mu,G,H,J,y)>=0 and R>0 and k>=1,"rate domain")
    sy=prev.sqrt_up(y);rates=[]
    for i in range(BINS):
        lo,hi=Q(i,BINS),Q(i+1,BINS)
        x0=prev.sqrt_up(1-lo)*sy/k
        cross=prev.sqrt_up(Q(1,4) if lo<=Q(1,2)<=hi else max(lo*(1-lo),hi*(1-hi)))
        hlin=max(Q(0),max(2*(mu*(1-q)+(J-k*k*NU)*q) for q in (lo,hi))+2*H*cross/k)
        glin=max(Q(0),2*(mu-k*k*NU*lo))
        common=2*k*k*R*x0
        z=G*x0+R
        rates.append(common+min(
            min(hlin*y+R*R/(2*d*NU),glin*y+z*z/(2*d*NU))
            +Q(27,5000)*(hi*y)**3/((1-d)*NU)**3 for d in prev.DELTAS))
    return min(BASE_RATE(b,R,k,y),max(rates))

def lower_time(b,R,k,y,Y,n):
    req(0<=y<Y and n>0,"crossing domain")
    step=(Y-y)/n;D=2**80
    vals=(step*D/upper_rate(b,R,k,y+i*step) for i in range(1,n+1))
    return Q(sum(v.numerator//v.denominator for v in vals),D)

def step_trial(b,R,k,y,h,parts=24):
    if y>=old.LIMIT:return None
    cap=min(old.LIMIT,max(y+1,2*y))
    if lower_time(b,R,k,y,cap,parts)<=h:return None
    l,r=y,cap
    for _ in range(14):
        m=(l+r)/2
        if lower_time(b,R,k,y,m,parts)>h:r=m
        else:l=m
    Y=hand.ceilq(r);t=lower_time(b,R,k,y,Y,parts)
    req(t>h and Y>=y,"strict outward endpoint")
    return dict(y_start=str(y),y_before_reanchor=str(Y),time_lower=str(t),
                scheme="TRACEFREE_JOINT_STRAIN",parts=parts)

def replay(ledger,initial):
    live=dict(initial);t=Q(0)
    for row in ledger:
        req(Q(row["t0"])==t and Q(row["t1"])>t,"contiguous time")
        h=Q(row["t1"])-t
        req(h==Q(row["macro_h"])*Q(row["fraction"]),"accepted time fraction")
        b={k:Q(v) for k,v in row["bounds"].items()};R=Q(row["R_exact"])
        j0,j1=Q(row["jump_L2_squared"]),Q(row["jump_curl_squared"])
        nxt={}
        for sk,z in row["chains"].items():
            k=int(sk)
            req(k in live and Q(z["y_start"])==live[k],"error reset or revived chain")
            req(z["scheme"]=="TRACEFREE_JOINT_STRAIN","scheme")
            Y=Q(z["y_before_reanchor"])
            L=lower_time(b,R,k,live[k],Y,int(z["parts"]))
            req(L==Q(z["time_lower"]) and L>h,"strict crossing replay")
            end=old.add_jump(Y,k,j0,j1)
            req(end==Q(z["y_after_reanchor"]) and end>=Y,"reanchor replay")
            nxt[k]=end
        req(bool(nxt),"empty accepted chain")
        live=nxt;t=Q(row["t1"])
    return t,live

def selftest():
    # Exact trace-free diagonal and off-diagonal fixtures. Test squared
    # inequalities instead of floating eigenvalues, with both signs.
    import itertools
    count=0
    for a,b in itertools.product(range(-3,4),repeat=2):
        s=(a,b,-a-b);J2=Q(2,3)*sum(v*v for v in s)
        for x,z in itertools.product(range(-3,4),repeat=2):
            m=(x,z,-x-z);q=-2*sum(v*w*w for v,w in zip(s,m));norm=sum(w*w for w in m)
            req(q<=0 or q*q<=J2*norm*norm,"joint diagonal")
            count+=1
        for v in s:req(v<=0 or v*v<=J2,"joint off diagonal")
    # Non-tracefree counterexample: S=diag(-2,1,1), M=diag(1,0,0).
    req(4**2>Q(2,3)*6,"trace constraint must not be dropped")
    for k in (1,2,4):
        b=dict(mu=Q(2),G=Q(5),H=Q(4),J=Q(3))
        R=Q(1,2);ys=[Q(i,16) for i in range(33)]
        fs=[upper_rate(b,R,k,y) for y in ys]
        req(all(x<=z for x,z in zip(fs,fs[1:])),"rate monotonic")
        req(all(f<=BASE_RATE(b,R,k,y) for f,y in zip(fs,ys)),"no scalar regression")
    BASE_TEST()
    print("NS_ADAPTIVE51_SELFTEST",json.dumps(dict(status="PASS",tracefree_fixtures=count,nontracefree_rejected=True)),flush=True)

def archive(args):
    p=args.archive;src=json.loads((p/"summary.json").read_text())
    req(src["scope"]=="ADAPTIVE50_CONDITIONAL_DIRECT_RESIDUAL_LEDGER","source scope")
    initial={int(k):Q(v) for k,v in src["initial_y"].items()}
    T,final=BASE_REPLAY(src["ledger"],initial)
    req(T==Q(src["last_conditional_time"]) and final=={int(k):Q(v) for k,v in src["final_y"].items()},"old replay")
    req(src["p"]==6 and T==Q(131,6400),"pinned campaign")
    live=dict(initial);ledger=[];rows=[];last=None
    for i,row in enumerate(src["ledger"]):
        macro=p/("macro_%02d"%i);ep=macro/"accepted_endpoint.npz"
        req(cert.sha(ep)==row["endpoint_sha256"],"endpoint source hash")
        a=json.loads((macro/"audit.json").read_text())
        fb0=[{k:Q(v) for k,v in z.items()} for z in a["field_bounds"]]
        b0,R=BASE_PREFIX(fb0,a["residual"],Q(row["fraction"]))
        req(b0=={k:Q(v) for k,v in row["bounds"].items()} and R==Q(row["R_exact"]),"old residual replay")
        with np.load(macro/"potential_controls.npz",allow_pickle=False) as f:
            req(int(f["p"])==6 and Q(str(f["interval"]))==Q(row["macro_h"]),"control metadata")
            controls=list(zip(f["ar"],f["ai"]))
        if last is not None:req(all(np.array_equal(x,y) for x,y in zip(last,controls[0])),"reference continuity")
        last,j0,j1=old.endpoint(controls,Q(row["fraction"]),6)
        with np.load(ep,allow_pickle=False) as f:
            req(all(np.array_equal(x,f[k]) for x,k in zip(last,("ar","ai"))),"endpoint coefficients")
        req(j0==Q(row["jump_L2_squared"]) and j1==Q(row["jump_curl_squared"]),"reanchor source replay")
        fb=[]
        for c in controls:
            u,d=old.compact_one(c,6)
            fb.append(geometry_bounds(*u,d,old.L,40))
        for x,z in zip(fb,fb0):
            req(all(x[k]==z[k] for k in ("mu","G","H")),"original geometry replay")
        b,R=prefix(fb,a["residual"],Q(row["fraction"]))
        h=Q(row["t1"])-Q(row["t0"]);nxt={};chains={}
        for k,y in live.items():
            z=step_trial(b,R,k,y,h)
            if z is None:continue
            end=old.add_jump(Q(z["y_before_reanchor"]),k,j0,j1)
            z["y_after_reanchor"]=str(end);nxt[k]=end;chains[str(k)]=z
        if not nxt:break
        ledger.append(dict(row,bounds={k:str(v) for k,v in b.items()},chains=chains));live=nxt
        v=dict(t=row["t1"],J=float(b["J"]),two_mu=float(2*b["mu"]),new={str(k):float(v) for k,v in live.items()},old={k:float(Q(v["y_after_reanchor"])) for k,v in row["chains"].items()})
        rows.append(v);print("NS_ADAPTIVE51_ARCHIVE_STEP",json.dumps(v),flush=True)
    t,final=replay(ledger,initial)
    result=dict(scope="ADAPTIVE51_ARCHIVED_CONDITIONAL_COMPARISON",source_sha256=cert.sha(p/"summary.json"),old_time=str(T),new_time=str(t),rows=rows,ledger=ledger,actual_R3_gate_entry="UNKNOWN",universal_regularity="UNKNOWN")
    args.out.mkdir(parents=True,exist_ok=False);old.dump(args.out/"summary.json",result)
    print("NS_ADAPTIVE51_ARCHIVE",json.dumps({k:v for k,v in result.items() if k!="ledger"}),flush=True)

def main():
    old.step_trial=step_trial;old.replay=replay;old.SCOPE=SCOPE
    old.rates_for_prefix=prefix;stab.field_bounds=geometry_bounds
    if len(sys.argv)>1 and sys.argv[1]=="archive":
        a=argparse.ArgumentParser();a.add_argument("mode");a.add_argument("--archive",type=Path,required=True);a.add_argument("--out",type=Path,required=True)
        args=a.parse_args();selftest();archive(args)
    else:
        old.selftest=selftest;old.main()

if __name__=="__main__":main()
