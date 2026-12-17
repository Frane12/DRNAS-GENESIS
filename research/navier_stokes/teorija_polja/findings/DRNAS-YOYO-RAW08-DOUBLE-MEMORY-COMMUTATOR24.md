# DRNAS YO-YO — cancellation of the quartic source inside the exact double memory 24
17 Dec 2026. Targeted continuation of WEIGHTED-TORQUE-MEMORY23 (97155024c2638571f52c2ebd52a3bee46c808954). Related BRIDGE-QUARTET-SPLIT11 and MIXED12 use a different inverse-viscous integrated triad multiplier; here the weight is exactly the frozen RAW08 time-dependent double-memory multiplier. No general novelty claim, no new DNS or proof admission.

## Exact on a smooth R3 prefix
Use the original b=P_{>=Q}u, n=-Leray(b.grad b), f=N_full-n, w=P_{>=Q}(n+f); K>Q fixed. Write A=|U|², gamma=nu(r²-K²), P=(U,N)-gamma A for r>K, S=P'+2nu r² P, and T=Tnu+T4, with Tnu=2nu Leray div(sum_j partial_j b tensor partial_j b), T4=-Leray[(b.grad)w+(w.grad)b]. All inner products real, hats and physical inner products related by unitary Parseval. At delay d>=0 let M=M_d be the real even Fourier multiplier W(r) exp(-2nu K²d)(1-exp(-2gamma d))/(2gamma) on r>K, zero elsewhere. It is self-adjoint, commutes with Leray and derivatives and M P_{>=Q}=M. At d=0 M=0. All expressions below evaluated at one physical time with M held fixed; d is set to the actual lag when integrating, not differentiated.

Expanding S of 23 gives S=|N|²+(U,That)+(fhat,N)-2gamma(U,N+fhat). The apparent positive quartic square and two other quartic terms have the exact joint cancellation
    <Mn,n>+<Mn,f>+<Mb,T4>
      = <w,[b.grad,M]b> + (1/2)<b,[w.grad,M]b> = C4(M).
Indeed divergence-free transport is skew-adjoint; <Mb,-(b.grad)w>=<w,(b.grad)Mb>. Insert (b.grad)Mb=M(b.grad)b+[b.grad,M]b. The first term is -<Mn,w> after Leray, exactly canceling the two square/cross terms since M P_{>=Q}=M. The other transport term is <b,(w.grad)Mb>=(1/2)<b,[w.grad,M]b>. This keeps actual signs, includes all far coupling through w, and is not a bound by the sum of absolute modewise works.
Consequently
    integral M(r) S(r) dxi = C4(M) + <Mb,Tnu> - 2<gamma M u,n+f>.
Here gamma M means the multiplier product on r>K. Substitute into the existing exact memory23:
    integral_s^t exp(-alpha(t-v)) integral W P(v) dxi dv
       = integral M_(t-s) P(s) dxi
         + integral_s^t [C4(M_(t-v)) + <M_(t-v)b,Tnu> - 2<gamma M_(t-v)u,n+f>] dv.
No change to the original C_K supremum, eligibility, or 3/16 threshold. The apparent norm-square source is now paid/canceled algebraically, leaving commutators and signed cubic viscous terms. The latter are not new physical dissipation. M has time units; C4(M) and the other terms have units energy/time; their time integrals are energy. No dropping far forcing or initial endpoint. At large r>=2K, M<=2 exp(-alpha d)/(3nu r²); this suppresses the weight, not necessarily its full nonlinear contribution. In the uncut test M=identity on the full solenoidal space with Q=0 the commutators vanish, consistent with conservation of nonlinear global energy. The actual RAW08 multiplier is nonconstant.

## Executed independent finite periodic operator check
Normalized (2pi)^3, Ngrid=16, real Gaussian input projected to solenoidal Fourier support max_i |k_i|<=4, zero mean; retained Galerkin outputs same mask. Products computed on full grid then restricted, no alias into retained support. Seed171224, 12 fields and whole-field reversals, K,Q=(1.5,.75),(2.5,1.25),(4,2), nu=.02,.2, d=.4/(nu K²). 144 correlated static full operator evaluations. Compare original quartic expression against both commutators, and independently the derivative definition of S (using U',N') against full reconstructed RHS. Maximum absolute quartic residual 4.0766001685454967e-17, full source residual 4.2847669856627135e-16. C4 positive 80 and negative 64, range [-.0057845683170271445,.0032221152774637024]. No universal sign. This is floating-point initial-operator verification, NOT independent time trajectories, N/dt convergence, or R3 certificate.
Reproduce with NumPy:
    import numpy as np
    N=16
    k=np.fft.fftfreq(N)*N
    kv=np.array(np.meshgrid(k,k,k,indexing='ij'))
    r2=np.sum(kv**2,axis=0); mask=(np.max(abs(kv),axis=0)<=4)&(r2>0)
    def proj(a): return (a-kv*np.sum(kv*a,axis=0)/np.where(r2,r2,1))*mask
    def fft(a): return np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    def phys(a): return np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    def adv(a,b):
        aa=phys(a); out=np.zeros_like(aa)
        for j in range(3): out+=aa[j]*phys(1j*kv[j]*b)
        return fft(out)*mask
    def inn(a,b): return np.vdot(a,b).real
    rng=np.random.default_rng(171224); errs=[]; vals=[]; full=[]
    for seed in range(12):
      u=proj(fft(rng.normal(size=(3,N,N,N))))
      for sign in [1,-1]:
       U=sign*u
       for K,Q in [(1.5,.75),(2.5,1.25),(4,2)]:
        b=U*(r2>=Q*Q); n=-proj(adv(b,b)); f=-proj(adv(U,U))-n; w=(n+f)*(r2>=Q*Q)
        tq=-proj(adv(b,w)+adv(w,b))
        for nu in [.02,.2]:
         d=.4/(nu*K*K); alpha=2*nu*K*K; gamma=nu*(r2-K*K)
         W=np.clip((r2-K*K)/(3*K*K),0,1); L=np.zeros_like(r2); active=gamma>0
         L[active]=np.exp(-alpha*d)*(-np.expm1(-2*gamma[active]*d))/(2*gamma[active]); M=W*L
         a=inn(n,M*n)+inn(f,M*n)+inn(M*b,tq)
         c=inn(w,adv(b,M*b)-M*adv(b,b))+.5*inn(b,adv(w,M*b)-M*adv(w,b))
         errs.append(abs(a-c)); vals.append(a)
         tv=2*nu*sum(proj(adv(1j*kv[j]*b,1j*kv[j]*b)) for j in range(3))
         dU=-nu*r2*U+n+f; dn=-nu*r2*n+tv+tq
         raw=inn(M*dU,n)+inn(M*U,dn)-2*inn(M*gamma*U,dU)+2*nu*inn(M*r2*U,n-gamma*U)
         rec=c+inn(M*b,tv)-2*inn(M*gamma*U,n+f); full.append(abs(raw-rec))
    print(len(errs),max(errs),max(full),sum(a>1e-13 for a in vals),sum(a<-1e-13 for a in vals),min(vals),max(vals))

## Scope / next
Read actual main, 23 including prior ledger and operations, QUARTET-SPLIT11, MIXED12, TRIAD-TIME09. Latest five Actions run IDs and five artifact IDs unchanged versus preceding report; no old archive or log replay, no exhaustive historical inventory, no new CI success confirmed. New local static checks only; DNS and native CORE NOT_RUN. No proof ledger, threshold, index, or schedule edits. Remaining obstacle: uniform fixed-data time-integrated signed estimate of commutators plus cubic terms with the actual M_d and B* normalization on late record windows. Existing BRIDGE bounds do not automatically apply to this multiplier. Next target a low/high commutator estimate for M_d with no loss of critical scaling, or apply this exact cancellation to available full-field histories. Global R3 OPEN.
