# Exact abstract moment–Hilbert obstruction to the strengthened tensor bridge

26 December 2026. **DOKAZANO as an abstract countermodel, NOT a Navier–Stokes counterexample.** The actual fixed-data R³ cumulative primitive remains **OTVORENO**. This audit asks whether even the new sharp tensor cap, the signed moment laws, the already finite clocks, and instantaneous Hilbert projection algebra alone force closure. It does not replace the missing full nonlinear evolution with this model.

## 1. Normalization and tensor bound

Use the main record ledger: ν=1, U=2E, Z=||∇u||², A=||Lu||², B=||L^(3/2)u||², L=−Δ; P=<N,Lu>, T=G_A=<N,L²u>. Let M=sup Z, X=M/Z0, c=Z/U, m=A/Z, γ=c/m, δ=1−γ, Δ=m−c, V=B/A−m, j=J_E/A=V+Δ²/m, ξ=T/A, n=ξ−c(3−γ). All exact source pairings are retained together.

The independent tensor improvement |ξ|≤sqrt(3/(10π))(AB)^(1/4) is a source-only bound: no viscosity is spent. The proof uses the common contraction against trace-free strain and the second derivative solenoidality, then Fourier angular projection (see independent tensor audit). In particular C_T^4=9/(100π²)>9/1000 by π<22/7 and π²<10. We impose even this improved bound on the model below.

## 2. One explicit scalar history; no reset

Let Z0=1, κ=1/32768, H=1/4096, v=1/4, t∈[0,T*) with T*=1/(2κ)=16384, and

    Z=M=(1−2κt)^(-1/2), X=Z, Z'=κZ³,
    U=65536(1+1/Z), A=HZ³, B=(1+v)A²/Z,
    p0=17/65536, g0=23/65536,
    P=p0 Z³, T=g0 A Z².

These obey U'=−2Z, Z'=2(P−A), A'=2(T−B) exactly. Indeed A'=3κH Z⁵ and B=(5/4)H²Z⁵. U is strictly decreasing to 65536>0 and E0=65536. The true record is always active. m=HZ², γ=1/[16(Z+1)]∈(0,1/32], v=V/m, K=UA/M²=16(Z+1)>1, and H=ν⁴A/(M²Z).

All old basic scalar weighted clocks in the current record proof are finite:
    ∫₀^{T*} Z dt=1/κ=32768, ∫a dt=H/κ=8, a=A/M².
    ∫ ξ/X dt=g0/κ=23/2.
    ∫ (B/A+c)/X dt finite, because B/(AX)=(1+v)HZ and c/X=1/U≤1/65536.
Consequently weighted j and slack individually have finite integral as well; the exact common record cost identity holds by differentiation. Both ∫|P|/M² and ∫|P|/(ZX) are p0/κ, finite (Z′>0). The normalized energy-log weights are finite by U'=−2Z and positive energy limit.

The sharpened tensor estimate holds on the entire history: (AB)^(1/4)=H^(3/4)(1+v)^(1/4)Z², and
    g0^4 < (9/1000)H³(1+v) < C_T^4 H³(1+v).
Also p0^4 < (64/243)H³, so the trace-free P bound holds. Both inequalities are strictly rational before the stated π estimate.

Yet n is positive and its unweighted integral diverges: c≤Z/65536 and γ≥0 imply
    n≥(23 Z²−3Z)/65536 ≥20Z²/65536.
More strongly, n−j=ξ−B/A−c≥(3Z²−Z)/65536≥2Z²/65536=κZ²=M'/M.
Since ∫ Z² dt=(1/κ)log Z→∞, both n and the source after the full j cost diverge. No physical j allocation is duplicated. This is a scalar obstruction to deducing unweighted closure from these inequalities alone, not a PDE realization.

Both gradient channels grow: AV=vH² Z⁵ and ZΔ² with Δ=HZ²−c, where dc/dZ=Z(Z+2)/[65536(Z+1)²]<1/65536 and dm/dZ=2HZ. j=V+mδ² also grows. η=ξ/(P/Z)=23/17, ell/m=1+v/δ≤39/31, so η>ell/m and the orthogonal source S_o=T−ell P=A Z²[g0−(1+v/δ)p0]>0 grows: δ increases and the positive bracket increases. Thus even simultaneous growth of the two channels and the orthogonal source is not excluded by the scalar clocks.

## 3. Instantaneous abstract spectral feasibility and both projection bounds

It is important that only consistent abstract moments are used. At each Z≥1 define x= vγ/(2δ)=γ/(8δ)∈(0,1/248], three dimensionless spectral locations x_1=x,x_2=1,x_3=2, positive mass weights for the Z-weighted spectral probability:
    w1=v/((1−x)(2−x)), w3=v/(2−x), w2=1−v/(1−x).

Direct algebra gives ∑w_i=1, ∑w_i x_i=1, ∑w_i x_i²=1+v, ∑w_i/x_i=1+v/(2x)=1/γ. Put λ_i=m x_i, U_i=Z w_i/λ_i, u_i=√U_i in a real abstract 3-dimensional Hilbert space, and L=diag(λ_i). Then ΣU_i=U, Σλ_iU_i=Z, Σλ_i²U_i=A, Σλ_i³U_i=B, all exactly. This is a positive spectral measure, not a Fourier L² field on R³.

Set
    q1=−7x/4096,
    q2=(11+17x)/[65536(3/4−x)],
    q3=(6−17x)/8192,
    N_i=Z² q_i u_i.

Then exactly ∑w_i q_i/x_i=0, ∑w_i q_i=p0, ∑w_i x_i q_i=g0. Hence <N,u>=0, <N,Lu>=P and <N,L²u>=T, including the full Gram decomposition. This construction obeys the prior abstract N-norm upper envelopes:
    ||N||² = Z³/H ∑w_i q_i²/x_i,
    ||L^(1/2)N||² = Z⁵∑w_i q_i².
Since x≤1/248, |q1|≤7x/4096, 0<q2≤1/4096 (33x≤1), 0<q3≤3/4096, one has
    Σw_i q_i²/x_i ≤(49/248+1+9/2)/4096²<6/4096²<H^(3/2),
    Σw_i q_i²≤9/4096²<H^(3/2).
These are strictly smaller than the bounds K6²H^(3/2) and K6²H^(3/2)[1+(1+v)^(1/4)]² using K6²=(2/√3)^3>1. Consequently the instantaneous *actual abstract* gradient Bessel and mixed L²/H¹ Bessel projections (with the genuine resolvent moments of this three-point measure) obey the usual Hilbert inequalities. This is not a presumption about the value of the R³ nonlinear operator: N is constructed as an abstract vector. It shows the scalar moment laws plus instantaneous Hilbert algebra and improved tensor norm estimate do not, on their own, force a uniform unweighted primitive.

No claim is made that every previous physical selector or trilinear cancellation holds for this model; in particular the three eigenvalues here are time-dependent, and the constructed N is NOT shown to equal −𝓟(u·∇u) or to generate u_t with any fixed spatial L. Thus the exact missing condition is the dynamical coupling between nonlinear transfers and a fixed spatial Fourier operator across time, not an additional arbitrary scalar moment inequality. There is no counterexample to regularity or to the actual NS cumulative conjecture.

## 4. Exact first failure of this construction under fixed-L evolution

The model is deliberately only three abstract spectral nodes, yet its incompatibility with the next moment equation can be located **without any uniform higher-moment estimate**. At each instant, the cubic annihilator on its instantaneous spectral support is

    L³u=(x+3)m L²u−(3x+2)m² Lu+2x m³ u.

If this were a differentiable history governed by a single fixed self-adjoint spatial operator L, the exact relation B'=2<u_t,L³u> would give

    B'_fixed=(x+3)m A'−(3x+2)m² Z'+2x m³ U'
            =H²Z⁷(7κ−4xH).

The dependence of x and m on time is **not frozen** in a differentiated polynomial identity: this is direct evaluation of the fixed-L moment derivative at the given instant, using the pointwise annihilator only in its pairing with u_t. The model instead prescribes B'_model=5(1+v)κH²Z⁷. Their difference is

    B'_model−B'_fixed = κH² Z⁷(−3/4+32x)
                       ≤ −(77/124) κH² Z⁷ <0,

because x≤1/248 and H/κ=8. Thus the abstract history already violates the *next exact spectral-moment evolution*, even with a compatible instantaneous abstract N and all three previous moment equations. This is a genuine algebraic obstruction to **this particular three-node construction** under fixed-L history. No additional moment has been bounded or used as a new dissipative resource; the identity only evaluates B′ via the exact finite support polynomial. It cannot be generalized to arbitrary broad Fourier spectra without further dynamics. In particular it does not exclude other scalar histories, higher-support histories, or genuine continuum NS solutions. It pinpoints why the missing fixed-operator nonlinear evolution is essential.

## 5. Implication for the new source cap

Write z=Z/M, τ'=M²/ν³ and use the exact n upper cap
    n/τ' ≤ C_T H^(3/4)√z(1+v)^(1/4)−Hγ(3−γ).
On a fresh sector this closes n≤0 when the RHS≤0, or pays the original signed source against the existing integrable clock or cost threshold without duplicate physical debit. The clock-cost gate C_T H^(3/4)√z(1+v)^(1/4)≤L H(1+v+γ)/X has the sufficient condition H(1+v)^3≥(C_T/L)^4 X⁴ z². These are valid uniform sufficient subregions, not automatic coverage. The model has X→∞, fixed H,v,z=1, so it remains outside these size gates eventually; γ→0 makes the net correction too small. Thus the strengthened cap is a real improvement, not a global closure. Existing owners must remain disjoint and all J_E/A and ¾D3 protected.

## 6. Reproduction

Run node verify_abstract_moment_hilbert_tensor.cjs in this folder: 4612 rational assertions on 256 exact sample states and global constants. The samples regress the analytical formulas, not the proof of continuous-time identities and not an NS simulation.

**DOKAZANO:** the abstract obstruction and exact finite-clock algebra above. **OTVORENO:** actual R³ existence of any same-fluid adverse divergent evolution, and the cumulative actual uncovered net source. **No global regularity claim.**
