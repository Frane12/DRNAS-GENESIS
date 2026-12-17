# DRNAS YO-YO — ultraviolet return and vanishing additive critical error 28
17 Dec 2026. Targeted continuation of STRESS-HALF-DERIVATIVE27 (d142ceaf54070c795510f86fccae164930208eee), direct restart18, stress reserve19, exact double memory23–24 and low acceleration25. Same frozen W,Q,K,B* and eligible RAW08 windows. RAW-GRAM-UV34 concerns a different Gram/enstrophy observable; its absorption is not imported. This alternative route estimates the combined signed memory through its exact direct-work representation, not separate absolute bounds on the commutators. No bibliographic novelty claim.

## Exact R3 cancellation and ultraviolet return bound
On a smooth real solenoidal finite-energy unforced NS prefix [0,T), nu>0, unitary Fourier transform, sufficient integrability. Let b=P_{>=Q}u, W=clip((r²-K²)/(3K²),0,1), B*=sup_[0,T) ||P_{>=K/2}u||²/2 (global prefix, not window-dependent). Let R>4K, c=P_{<=R}b, h=b-c, v=(1-W)b=(1-W)c, supported at r<2K. Define J(b)=-<Wb,(b.grad)b> and J(c) analogously. Skew transport gives <b,(b.grad)b>=<c,(c.grad)c>=0; therefore
    J(b)-J(c)=-<grad v,b tensor b-c tensor c>
             =-<grad v,h tensor b+c tensor h>.
Here (grad v)_ij=partial_j v_i and tensor(x,y)_ij=x_i y_j. The test W u in J_near equals W b. Leray cancels in these solenoidal tests; local pressure traction is not claimed zero.
In each remaining product one leg has radius >R and the other necessarily >R-2K, since grad v is supported below 2K. Thus with b_*=P_{>R-2K}b, c_*=P_{>R-2K}c,
    J(b)-J(c)=-<grad v,h tensor b_*+c_* tensor h>.
Let Y_L=||grad P_{>L}u||² and E0=||u(0)||²/2. Holder and Fourier Poincare give
    |J(b)-J(c)| <= ||grad v||_infty ||h||2 (||b_*||2+||c_*||2)
                  <= 2 ||grad v||_infty Y_(R-2K)/(R-2K)^2 .
The gradient norm is Frobenius pointwise. Fourier-ball Cauchy (W in [0,1]) gives ||grad v||_infty <= sqrt(E0)(2K)^(5/2)/(sqrt(5) pi). This uses the ordinary energy law only and no monotone tail assumption. The high-high return is not claimed sign-definite. Define U_K=sup_I int_I |J(b)-J(c)| over the original eligible windows (or all short windows). Then
    (2K/nu²) U_K <= [2^(9/2)/(sqrt(5) pi)] sqrt(E0) K^(7/2)/(nu² (R-2K)^2) int_0^T Y_(R-2K) .
Choose R_K=4K+K0^(-3/4)K^(7/4), K0 fixed inverse length. Because int_0^T Y<=E0/nu, dominated convergence gives
    (2K/nu²) U_K -> 0
on one fixed trajectory. This is absolute critical-unit vanishing, not necessarily U_K/B*->0 when B* is arbitrarily tiny. On dangerous scales where K B*/nu² is bounded below by a positive constant it does give normalized vanishing. Dimensions: U_K energy, K/nu² reciprocal energy, R_K inverse length. No rate for the enstrophy-tail integral.

## Conditional R3: additive-error continuation, no prior lower bound on B*
Keep the full original viscous reserve D_extra=int (r²-K²)W|uhat|² (not truncated). Define C_tr(K)=sup_I [int_I exp(-alpha(t-v)) (J(c)(v)-nu D_extra(v))dv]_+/B*, alpha=2nu K², zero if B*=0. This may be smaller or larger than C_K. The exact combined source+initial double memory of 23–24 equals the original direct effective near memory, so replacing J(b) by J(c) in that memory introduces only an additive energy error <=U_K, not a second dissipation. Far memory <=e_K B*, e_K=o(1) from reduction17. Let h0=1-exp(-2). Applying the direct restart argument18 with absolute source cap (C_tr+e_K)B*+U_K gives
    F* <= F(0)+B* max(rho+C_tr+e_K,(C_tr+e_K)/h0)+U_K/h0.
For sharp critical tail M_L=L sup_t F_L(t)/nu², F_(2K)<=F and B*=F_(K/2)*, hence
    M_(2K) <= 4 max(rho+C_tr+e_K,(C_tr+e_K)/h0) M_(K/2)
              + Y(0)/(nu² K) + 2K U_K/(nu² h0).
The two additive errors vanish; same two-octave recurrence and sufficient TAIL-POOL09 continuation assumptions as 18. Therefore limsup_dyadic C_tr(K)<3/16 is sufficient for the same conditional continuation without any lower bound on B*. No assertion that this strict inequality holds. This does not imply the original normalized C_K threshold at every K and does not change original RAW08 S_K. Remaining near work uses input legs in [Q,R_K], output may extend to 2R_K, but complement formula tests only frequencies <2K. Intermediate band still grows relative to K, not an adjacent-shell reduction. Material K, signed pressure and B_hi bridge remain open. No double counting: D_extra stays in the original direct F equation once. This does not separately bound the high acceleration commutators.

## Executed independent finite static check (T3)
Local NumPy script, seed171228, normalized 2pi torus Fourier means, grid40^3, four random projected zero-mean fields supported in cube max|k_i|<=10, L2 normalized. Cuts (K,Q,R)=(1.5,.5,7),(2,.75,9),(2.5,1,11). 12 correlated cases. Recomputed J(b)-J(c) via advective FFT and restricted stress contraction independently; max discrepancy 8.294146619514109e-17, max actual absolute / measured Holder cap .0023117759284959362, seven positive and five negative. All satisfy Holder cap and its Poincare relaxation. No R3 constants used in these normalized T3 tests; no time integration, N/dt convergence or full-state late-record replay.
Reproduce:
    import numpy as np
    N=40; k=np.fft.fftfreq(N)*N
    kv=np.array(np.meshgrid(k,k,k,indexing='ij')); r2=(kv**2).sum(0); r=np.sqrt(r2)
    mask=(np.max(abs(kv),axis=0)<=10)&(r>0)
    fft=lambda a: np.fft.fftn(a,axes=(-3,-2,-1),norm='forward')
    phys=lambda a: np.fft.ifftn(a,axes=(-3,-2,-1),norm='forward').real
    inn=lambda a,b: np.vdot(a,b).real
    norm=lambda a: np.sqrt(inn(a,a))
    def adv(a,b):
        p=phys(a); z=np.zeros_like(p)
        for j in range(3): z+=p[j]*phys(1j*kv[j]*b)
        return fft(z)*mask
    rng=np.random.default_rng(171228); rows=[]
    for i in range(4):
        u=fft(rng.normal(size=(3,N,N,N))); u=(u-kv*(kv*u).sum(0)/np.where(r2,r2,1))*mask; u/=norm(u)
        for K,Q,R in [(1.5,.5,7),(2,.75,9),(2.5,1,11)]:
            W=np.clip((r2-K*K)/(3*K*K),0,1); b=u*(r>=Q); c=b*(r<=R); h=b-c; v=(1-W)*b
            gradv=np.array([phys(1j*kv[j]*v) for j in range(3)])
            L=np.sqrt((gradv**2).sum((0,1))).max()
            bh=b*(r>R-2*K); ch=c*(r>R-2*K)
            hp,bhp,chp=map(phys,(h,bh,ch))
            stress=-sum(np.mean(gradv[j,i]*(hp[i]*bhp[j]+chp[i]*hp[j])) for j in range(3) for i in range(3))
            diff=-inn(W*b,adv(b,b))+inn(W*c,adv(c,c))
            cap=L*norm(h)*(norm(bh)+norm(ch)); cap2=2*L*norm(r*bh)**2/(R-2*K)**2
            assert abs(diff-stress)<1e-12 and abs(diff)<=cap+1e-12 and cap<=cap2+1e-12
            rows.append((diff,stress,cap,cap2,abs(diff-stress)))

## Operations and next
Verified HEAD d142ceaf and finding27, inspected signed near reduction17 and RAW-GRAM-UV34; latest five Actions run IDs 49960039050/49959347987/49953385565/49953378033/49953348826 and artifact IDs 17072824842/17072604286/17072559249/17071405764/17071150446 unchanged. Focused analytic cycle, no new historical inventory or log replay; no new native CORE/DNS (NOT_RUN), proof ledger, threshold, index or schedule edits. Next: reduce or control the remaining intermediate-band signed work at fixed-data critical records, retaining full reserve; not another absolute bound on the same removed UV sector. R3 OPEN.
