"""IRS-17: global Bernstein coefficient minimax; rational replay only.

Numerical minimization is a generator, not an oracle. The exact certificate
is the IRS-15 all-time barrier with an elevated vector residual envelope.
"""
from fractions import Fraction as F
from math import comb
from . import ns62 as h, ns61 as t61, ns60, ns_fourier as ns

VERSION="ns64-bernstein-minimax-v1"
POLICIES=((4,12,8),(6,18,8),(1,0,0))
ELEVATION=32

def recipe(w,d,limit,c,coeff,check=lambda:None):
    return h.optimized_recipe(w,d,limit,c,coeff,check,policies=POLICIES)

def vector_bernstein(field,degree=ELEVATION,check=lambda:None):
    """Elevate vector coefficients BEFORE applying a convex norm."""
    if any(r or j<2 for k,r,j,p in field):raise ValueError("expected z² polynomial")
    m=max((j-2 for k,r,j,p in field),default=0)
    n=max(m,degree)
    if n>64:raise ns.WorkLimit("minimax envelope degree")
    weights=[[F(comb(i,j),comb(n,j)) for j in range(min(i,m)+1)] for i in range(n+1)]
    out=[]
    for i in range(n+1):
        check()
        row=ns.vector_map()
        for (k,r,j,p),v in field.items():
            if j-2<=i:ns.accumulate(row,(k,p),v,weights[i][j-2])
        out.append(ns.clean(row))
    return out

def exact_residual_envelope(R,check=lambda:None):
    return [t61.up(h.renewal_h1(v)) for v in vector_bernstein(R,ELEVATION,check)]

def residual_bounds(f,D):
    """For Q=D²R/z², f_i >= ||Q_i||H1, denominator coefficients positive."""
    n=len(f)-1;D2=h.poly_mul(D,D)
    den=h.bernstein(D2,n)
    if min(den)<=0:raise ArithmeticError("nonpositive residual denominator")
    normalized=t61.up(max(a/b for a,b in zip(f,den)))
    actual=[F(0),F(0)]+[a*F((i+1)*(i+2),(n+1)*(n+2)) for i,a in enumerate(f)]
    actual_den=h.bernstein(D2,n+2)
    actual=t61.up(max(a/b for a,b in zip(actual,actual_den)))
    return normalized,actual

def model(w,degree,support,c,check=lambda:None,max_degree=12):
    """Floating evaluation and adjoint of the Bernstein vector ratio bound.

    Exact polynomial product weights are converted to float only here.
    Every ordered Fourier pair and output mode contributes. No collocation
    interpolation or residual sampling is used in this objective.
    """
    import numpy as np
    from scipy.special import logsumexp
    state=ns.initial(w)
    if any(p!=1 for k,p in state) or not support:raise ValueError("odd data required")
    W=sorted(support+[tuple(-i for i in k) for k in support])
    K=np.asarray(W,dtype=float);k2=(K*K).sum(axis=1)
    index={k:i for i,k in enumerate(W)}
    output=sorted(set(W)|{tuple(a+b for a,b in zip(p,q)) for p in W for q in W if any(a+b for a,b in zip(p,q))})
    outindex={k:i for i,k in enumerate(output)}
    O=np.asarray(output,dtype=float);o2=(O*O).sum(axis=1)
    wi=np.asarray([outindex[k] for k in W],dtype=int)
    pairs=[(i,j,outindex[s]) for i,p in enumerate(W) for j,q in enumerate(W)
           if any(s:=tuple(a+b for a,b in zip(p,q)))]
    ip,iq,io=np.asarray(pairs,dtype=int).T
    Q=K[iq]
    pos=np.asarray([index[k] for k in support],dtype=int)
    neg=np.asarray([index[tuple(-i for i in k)] for k in support],dtype=int)
    basis=np.zeros((len(support),2,3))
    for i,k in enumerate(support):
        pivot=max(range(3),key=lambda j:abs(k[j]))
        for n,j in enumerate(j for j in range(3) if j!=pivot):
            basis[i,n,j]=1;basis[i,n,pivot]=-k[j]/k[pivot]
    amplitudes=np.asarray([[float(v) for v in state.get((k,1),ns.ZERO)] for k in W])
    amp=float(np.max(np.abs(amplitudes)));scale=max(1e-8,min(amp,amp*amp))
    D=h.poly_pow([F(1+c),F(-c)],degree);D2=h.poly_mul(D,D)
    m=degree+max((2*ns.dot(k,k)-2 for k,p in state),default=0)
    if m>max_degree:raise ns.WorkLimit("minimax model degree")
    n=max(ELEVATION,2*m+2)
    db=h.bernstein(D2,n);den=np.asarray(list(map(float,db)))
    if min(db)<=0:raise ArithmeticError("model denominator")
    heat=np.zeros((m+1,len(W),3))
    for i,k in enumerate(W):
        if np.any(amplitudes[i]):
            coeff=h.bernstein([F(0)]*(2*ns.dot(k,k)-2)+D,m)
            heat[:,i,:]=np.asarray(list(map(float,coeff)))[:,None]*amplitudes[i]
    phi=np.zeros((m+1,degree))
    for j in range(1,degree+1):
        poly=[F(0)]*(degree-j)+h.poly_scale(h.poly_pow([F(1+c),F(-(1+c))],j),comb(degree,j))
        phi[:,j-1]=list(map(float,h.bernstein(poly,m)))
    L0=np.zeros((n+1,m+1));L1=np.zeros_like(L0)
    for i in range(m+1):
        check()
        p=[F(0)]*i+h.poly_scale(h.poly_pow([F(1),F(-1)],m-i),comb(m,i))
        dp=h.poly_mul(D,p)
        deriv=h.poly_add(h.poly_mul(D,h.poly_derivative(p)),h.poly_scale(h.poly_mul(h.poly_derivative(D),p),-1))
        lin=h.poly_add(dp,[F(0)]+h.poly_scale(deriv,F(1,2)))
        L0[:,i]=np.asarray(list(map(float,h.bernstein(lin,n))))/den
        L1[:,i]=np.asarray(list(map(float,h.bernstein(dp,n))))/den
    L=L0[:,:,None]-L1[:,:,None]*k2[None,None,:]
    # B_i,m B_j,m z², elevated to degree n and divided by (D²)_ell.
    T=np.zeros((n+1,m+1,m+1))
    a=2*m+2
    for i in range(m+1):
        for j in range(m+1):
            k=i+j+2
            for ell in range(k,min(n,k+n-a)+1):
                T[ell,i,j]=float(F(comb(m,i)*comb(m,j)*comb(n-a,ell-k),comb(n,ell))/db[ell])
    def evaluate(flat,beta=None,normalizer=1.0):
        check()
        coords=np.asarray(flat).reshape(degree,len(support),2)*scale
        vec=np.einsum("jpi,pic->jpc",coords,basis)
        C=np.zeros((degree,len(W),3));C[:,pos,:]=vec;C[:,neg,:]=-vec
        A=heat+np.einsum("ij,jkc->ikc",phi,C)
        left=A[:,ip,:];right=A[:,iq,:]
        fac=np.einsum("ipc,pc->ip",left,Q)
        nl=np.zeros((m+1,m+1,len(output),3))
        np.add.at(nl,(slice(None),slice(None),io,slice(None)),fac[:,None,:,None]*right[None,:,:,:])
        res=np.einsum("lij,ijoc->loc",T,nl,optimize=False)
        res-=np.sum(res*O[None,:,:],axis=2)[:,:,None]*O[None,:,:]/o2[None,:,None]
        res[:,wi,:]+=np.einsum("lik,ikc->lkc",L,A)
        sq=np.einsum("loc,o,loc->l",res,o2,res)
        if beta is None:return sq
        normalized=sq/normalizer
        logsum=logsumexp(beta*normalized)
        value=float(logsum/beta)
        weights=np.exp(beta*normalized-logsum)
        g=2*weights[:,None,None]*o2[None,:,None]*res/normalizer
        gn=g-np.sum(g*O[None,:,:],axis=2)[:,:,None]*O[None,:,:]/o2[None,:,None]
        go=np.einsum("lij,loc->ijoc",T,gn,optimize=False)[:,:,io,:]
        gf=np.einsum("ijpc,jpc->ip",go,right)
        gr=np.einsum("ijpc,ip->jpc",go,fac)
        ga=np.einsum("lik,lkc->ikc",L,g[:,wi,:])
        np.add.at(ga,(slice(None),ip,slice(None)),gf[:,:,None]*Q[None,:,:])
        np.add.at(ga,(slice(None),iq,slice(None)),gr)
        gc=np.einsum("ij,ikc->jkc",phi,ga)
        grad=scale*np.einsum("jpc,pic->jpi",gc[:,pos,:]-gc[:,neg,:],basis)
        return value,grad.ravel()
    return evaluate,scale,{"bernstein_degree":n,"positive_modes":len(support),"residual_wavevectors":len(output)}

def refine(w,d,limit,c,warm,check,*,max_degree=12,betas=(16,64,256),iterations=100,lock_first=False):
    import numpy as np
    from scipy.optimize import minimize
    support=[tuple(row["k"]) for row in warm]
    evaluate,scale,metrics=model(w,d,support,c,check,max_degree=max_degree)
    flat=np.asarray([row["values"] for row in warm],dtype=float).transpose(1,0,2).ravel()/(h.OPTIMIZED_GRID*scale)
    initial=float(np.max(evaluate(flat)));norm=max(initial,1e-30)
    beta=16
    val,grad=evaluate(flat,beta,norm)
    direction=np.sin(np.arange(1,len(flat)+1,dtype=float));direction/=np.linalg.norm(direction)
    eps=1e-6
    fd=(evaluate(flat+eps*direction,beta,norm)[0]-evaluate(flat-eps*direction,beta,norm)[0])/(2*eps)
    exact=float(grad@direction)
    err=abs(fd-exact)/max(1.0,abs(fd),abs(exact))
    if not np.isfinite(err) or err>1e-4:raise ArithmeticError("minimax gradient check")
    best=flat.copy();best_value=initial;stages=[]
    bounds=[(-16,16)]*len(flat)
    if lock_first:
        for i in range(2*len(support)):bounds[i]=(float(flat[i]),float(flat[i]))
    for beta in betas:
        check()
        result=minimize(lambda x:evaluate(x,beta,norm),flat,jac=True,method="L-BFGS-B",
                        bounds=bounds,
                        options={"maxiter":iterations,"maxfun":iterations+40,"ftol":1e-11,"gtol":1e-8})
        if not np.all(np.isfinite(result.x)):raise ArithmeticError("nonfinite minimax")
        flat=result.x
        v=float(np.max(evaluate(flat)))
        if v<best_value:best,best_value=flat.copy(),v
        stages.append({"beta":beta,"iterations":int(result.nit),"calls":int(result.nfev),
                       "converged":bool(result.success),"floating_bound":float(np.sqrt(v))})
    rounded=np.rint(best.reshape(d,len(support),2)*scale*h.OPTIMIZED_GRID).astype(np.int64)
    serialized=[{"k":list(k),"values":rounded[:,i,:].tolist()} for i,k in enumerate(support)]
    quantized=rounded.astype(float).ravel()/(scale*h.OPTIMIZED_GRID)
    metrics.update({"generator":"bernstein_softmax_minimax","stages":stages,
                    "floating_warm_bound":float(np.sqrt(initial)),
                    "floating_refined_bound":float(np.sqrt(np.max(evaluate(quantized)))),
                    "gradient_check_relative_error":float(err)})
    return serialized,metrics

def envelopes(P,R,mode,degree,check=lambda:None):
    if type(degree) is not int or degree not in (0,ELEVATION):raise ValueError("envelope degree")
    if degree==0:return h.compact_envelopes(P,R,mode,check)
    g,_=h.compact_envelopes(P,{},mode,check)
    return g,exact_residual_envelope(R,check)

def search(task,w,check):
    attempts=[]
    try:
        for d,limit,c in POLICIES:
            check()
            try:
                warm,wm=h.optimized_candidate(w,d,limit,c,check)
                if warm is None:
                    attempts.append(dict(wm,degree=d,mode_limit=limit,denominator_scale=c))
                    continue
                P,D,R=recipe(w,d,limit,c,warm,check)
                wf=exact_residual_envelope(R,check);warm_bound,warm_actual=residual_bounds(wf,D)
                candidates=[(warm_bound,warm_actual,warm,P,D,R,wf,dict(wm,stage="warm"))]
                if limit:
                    try:
                        coeff,metrics=refine(w,d,limit,c,warm,check)
                        RP,RD,RR=recipe(w,d,limit,c,coeff,check)
                        rf=exact_residual_envelope(RR,check);bound,actual=residual_bounds(rf,RD)
                        metrics["exact_warm_bound"]=str(warm_bound)
                        metrics["exact_refined_bound"]=str(bound)
                        candidates.append((bound,actual,coeff,RP,RD,RR,rf,dict(metrics,stage="refined")))
                    except (ns.WorkLimit,ArithmeticError,ValueError) as exc:
                        attempts.append({"degree":d,"mode_limit":limit,"denominator_scale":c,
                                         "status":"REFINEMENT_REJECTED","reason":str(exc),
                                         "exact_warm_bound":str(warm_bound)})
                # Exact bounds, not floating scores, decide candidate order.
                for bound,actual,coeff,P,D,R,f,metrics in sorted(candidates,key=lambda row:(row[0],row[1])):
                    check()
                    g,legacy=h.compact_envelopes(P,R,"strain",check)
                    metrics=dict(metrics,degree=d,mode_limit=limit,denominator_scale=c,
                                 exact_F_over_z2_upper=str(bound),exact_F_upper=str(actual),
                                 legacy_F_over_z2_upper=str(t61.up(h.positive_ratio_upper(h.bernstein_power(legacy),h.poly_mul(D,D),64))),
                                 initial_F_upper=str(f[-1]),reference_terms=len(P),full_residual_terms=len(R))
                    for mode in ("strain","signed"):
                        if mode=="signed":g,_=h.compact_envelopes(P,{},mode,check)
                        for elev,env in ((ELEVATION,f),(0,legacy)):
                            check()
                            proof,report=h.optimized_barrier_search(g,env,D,check)
                            attempts.append(dict(metrics,**report,envelope=mode,residual_degree=elev,
                                                 status="PASS" if proof is not None else "NO_GLOBAL_BARRIER"))
                            if proof is not None:
                                return {"method":VERSION,"task_sha256":t61.digest(task),"degree":d,
                                        "mode_limit":limit,"denominator_scale":c,"coefficients":coeff,
                                        "envelope":mode,"residual_degree":elev,"proof":proof},attempts
            except ns.WorkLimit:
                attempts.append({"degree":d,"mode_limit":limit,"denominator_scale":c,"status":"FOURIER_WORK_LIMIT"})
            except ArithmeticError as exc:
                attempts.append({"degree":d,"mode_limit":limit,"denominator_scale":c,"status":"CANDIDATE_REJECTED","reason":str(exc)})
    except TimeoutError:
        attempts.append({"status":"DEADLINE"})
    return None,attempts

def verify(task,cert):
    """Only exact arithmetic; never invoke SciPy, model, or refine."""
    try:
        if set(cert)!={"method","task_sha256","degree","mode_limit","denominator_scale","coefficients","envelope","residual_degree","proof"}:return False
        if task.get("method")!="minimax_bootstrap" or cert["method"]!=VERSION or cert["task_sha256"]!=t61.digest(task):return False
        _,order,w=ns.parse(task)
        if order!=3:return False
        P,D,R=recipe(w,cert["degree"],cert["mode_limit"],cert["denominator_scale"],cert["coefficients"])
        g,f=envelopes(P,R,cert["envelope"],cert["residual_degree"])
        row=cert["proof"]
        if type(row) is not dict:return False
        expected=h.rational_certificate_row(g,f,D,ns.rational(row["q"]),row["shape_a"],row["shape_c"],
                                             row["shape_r"],row["split"],row["elevation"])
        return expected is not None and expected==row
    except (ValueError,TypeError,KeyError,ArithmeticError,IndexError,OverflowError,ns.WorkLimit):
        return False
