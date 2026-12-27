# Exact general record-rescaled NS dynamics: arbitrary evolving shape, no imposed D=0

26 Dec 2026. **DOKAZANO** on each actual smooth R³ prefix, ν>0. A finite maximal time is used only as adversarial hypothesis. This is a coordinate identity, not a new unconditional closure.

Use U=||u||², Z=||∇u||², A=||Lu||², B=||L^(3/2)u||², L=−Δ; M(t)=max_{r≤t}Z(r), q=M/Z0, H=A/Z³, D=(log H)' in the new user's convention. For nonzero data Z0>0. M is locally AC and nondecreasing. Rescale *every* actual trajectory by

    s(t)=∫₀ᵗ q(r)² dr, y=q(t)x,
    u(x,t)=q(t) v(y,s), p(x,t)=q(t)² π(y,s),
    α(s)=q'(t)/q(t)³≥0.

The full transformed equation, a.e. on each smooth prefix, is

    v_s+(v·∇)v+∇π=νΔv−α(v+y·∇v), div v=0.

No restriction on v(y,s), translation, phase, helical content, concentration centers, or profile is imposed. This is the actual full nonlinear NS equation in a time-varying common dilation, not the rigid selfsimilar substitution. No pressure projection or generated modes deleted. All rescaled moments below have subscript v.

## 1. Exact signed rescaled moments and record constraints

    U=q^-1 U_v, Z=q Z_v, A=q³ A_v, B=q⁵ B_v,
    P=q³ P_v, GA=q⁵ GA_v,
    U_v,s=αU_v−2νZ_v,
    Z_v,s=2P_v−2νA_v−α Z_v,
    A_v,s=2GA_v−2νB_v−3α A_v.

These follow by change of variables from exact physical moments and do not require integration of the dilation term against unbounded spatial derivatives. Since q=M/Z0, Z_v=Z0 Z/M≤Z0. The growing-record measure is α ds; on α>0, Z=M a.e., so Z_v=Z0 and Z_v,s=0 a.e. there. Hence the dilation coefficient actually satisfies

    α=(2P_v−2νA_v)/Z0 on α>0, and α=0 off that support.

Sharp enstrophy inequality from the proved H¹ link Z′≤Z³/(18ν³) yields at growing record
    0<α=Z0² M′/M³≤Z0²/(18ν³).
Also |P_v|≤C_P Z_v^(3/4) A_v^(3/4), C_P⁴=64/243. On records with α>0, νA_v<P_v, so
    0<A_v/Z0³ < C_P⁴/ν⁴,
or H<C_P⁴/ν⁴ there. No analogous uniform upper on all off-record H is asserted. Cauchy gives H≥1/(UZ) everywhere, which can tend zero if Z unbounded; neither positive lower limit nor convergence required.

H=A_v/Z_v³ exactly and D=q² ∂_s log(A_v/Z_v³). On the growing record, D/q²=A_v,s/A_v. Hence D=0 constrains only one scalar moment instantaneously: it is not v_s=0, not a fixed phase or spectrum, and not a necessary consequence of finite-time singularity. For the actual CORE double-repair witness even D=D′=0 need not imply D″=0.

## 2. Finite maximal time, all shapes and rates

Assume a finite maximal smooth time T*>0 and unbounded Z (otherwise the independently proved H¹ continuation applies). From Z′≤Z³/(18ν³) one obtains (Z^-2)'≥−1/(9ν³). Integrating from any t to a sequence t_n→T* with Z(t_n)→∞ gives

    Z(t)≥3ν^(3/2)/√(T*−t).

In particular q=M/Z0 also satisfies this lower blow-up rate and s(t)=∫q² dt→∞. Thus every such finite-time singularity, including intermittent/oscillatory or Type II possibilities, is a global-in-s trajectory of the transformed equation with

    bounded homogeneous enstrophy Z_v≤Z0,
    α≥0, ||α||∞≤Z0²/(18ν³),
    ∫₀^∞ α ds=lim log q=∞,
    ∫₀^∞ Z_v/q ds=∫₀^{T*} Z dt≤E0/ν.

This is not a classification by the usual velocity/vorticity Type I norm; the time rescaling uses the actual running enstrophy maximum only. It allows arbitrary increasingly rapid physical concentration, in particular α may vanish, oscillate, or stay bounded away from zero in scaled time. U_v=qU may grow without bound if U has a positive limit, so no rescaled L² compactness is assumed. The finite weighted energy law in s does not imply unweighted ∫Z_v ds.

For reference, only under the additional *illustrative* differentiable pure powers Z~z_* (T*−t)^−a, A~a_* (T*−t)^−b at growing records, the necessary scalar inequalities include 1/2≤a<1 from H¹ and energy, (a+4)/3≤b≤3a from the signed Z law and P bound, and b≥2a by U≤U0; weighted ∫A/M² finite requires b−2a<1. Except at a=1/2 where these force b=3a, they permit b<3a, giving asymptotic D<0 in this power ansatz. They do not prove any such power history is actual NS. Standard Type I/II are broader; no exclusion from these scalar inequalities.

## 3. Exact target under the FULL rescaled dynamics

Let c=Z/U, m=A/Z, γ=c/m, j=J_E/A, n=GA/A−νc(3−γ). Then c=q² c_v,m=q²m_v, γ=γ_v,j=q²j_v,n=q²n_v. With actual mask mapped under s(t),

    ∫₀ᵗ 1_Urem n dr = ∫₀^{s(t)} 1_Urem,v n_v ds,
    ∫νj dr = ∫νj_v ds.

No hidden weighting or new dissipation. K=UA/M²=U_v A_v/Z0², Φ=log_+K. Exact common signed record terms become

    Φ_s + 2α + 2ν 1_Ω (B_v/A_v+c_v) = 2 1_Ω GA_v/A_v,

including all switches by AC chain rules. Its disjoint paid-source reformulation retains full j_v. Thus the original unweighted target is exactly the same in rescaled time, and singularity would require this account to accommodate divergent ∫α. There is no assumption of future reversal or finite profile limit.

All actual advective and pressure couplings remain in v_s. A stationary rescaled nonzero L³ profile with α constant positive falls into the known exclusion of backward Leray profiles (Nečas–Růžička–Šverák 1996, https://doi.org/10.1007/BF02551584), but the hypotheses need not hold on an evolving or intermittent profile. The exact coordinate identity above does not prove convergence or compactness toward such a profile. No full classification/general contradiction claimed.

**OTVORENO**: actual uniform net upper primitive on every unpaid sector, in either time coordinate. The verified model/finite-witness exclusions are genuine, but no proof of global regularity. Full J_E/A and original ¾D3 protected.
