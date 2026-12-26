# DIRECT RECORD COEFFICIENT C — keep the exact enstrophy-record measure
24 Dec 2026. **Exact signed partial closure; the unrestricted cumulative signed source remains OPEN.** This note addresses the requested coefficient C=J_r/(1+L²) directly. Do not equate enstrophy records with the earlier critical product records.

## 1. Exact coefficient and kinetic-energy clock
E=||u||²/2, Z=||omega||², H=P-D=Z'/2, E'=-νZ, ν>0. M(t)=max_{s<=t} Z(s), L=log(M/Z0). The record envelope is locally absolutely continuous on smooth prefixes; L'=2H/Z on advancing records and zero elsewhere a.e. Define j_r=1_{advancing record}H_+²/Z³, J_r=∫j_r, F=H/(2Z²) on advancing records. J_r'=F L', so J_r is a locally absolutely continuous function of L there (flat in time when L is flat). Exactly
    dC/dL=(F−2LC)/(1+L²),  C=J_r/(1+L²).
The derivative in L is meant a.e. in record measure, not on nonrecord time intervals. In physical time C'=(F−2LC)L'/(1+L²).
Advancing record kinetic energy expenditure satisfies
    (−E')dt=ν/(4F) dL .
Energy lost off advancing records is an additional nonnegative cost, not hidden in dL. This identity is not a bound on F: it controls its reciprocal integral. For an exact record span [L_s,L_t], c=E(s)−E(t), 
    c [(1+L_t²) C(t)−(1+L_s²)C(s)] >= ν (L_t−L_s)²/4 .
Cauchy gives this without a duration assumption. If record levels tend to infinity with finite E, C tends to infinity by arbitrarily small energy tails, as previously proved. Thus a uniform bound on C implies strong H¹ continuation for admissible smooth finite-energy H¹ data on R³.

## 2. Direct existing shifted high-sector stock (not the product stock!)
On advancing ENSTROPHY records N=M=Z (off records M>=Z), gamma=νZ/E. Use the same physical cutoff but this M:
    ell=2ν² M/E, ell_a=ell+4ν a M(1+L), A=a(1+L), a>0 fixed from u0,ν.
ell'/ell=L'+gamma>=0; ell_a'>=0. Important: N'/N=L', NOT L'+gamma here. Consequently the storage differentiation yields gamma+4L', not the product-record factor 5gamma+4rho'. Do not transfer a reserve from the product to enstrophy records.
Let c=−Δu−(Z/(2E))u, Lamb vector b=u×omega, g=c−b/(2ν), chi_a=|b|²−ell_a r², eta_a=chi_a+(u·omega)², r²=|omega|². On advancing enstrophy records exact completion gives
    H−A Z² = ∫chi_a/(4ν)−ν∫|g|².
Thus h=(H/Z²−A)_+ satisfies h<=S_C,a/(4ν), where S_C,a=M^-2 ∫(eta_a)_+. The exact negative chi_a part and original mismatch can be retained once; the extra product-record negative baseline −ν/(2E) **does not exist here**. This follows from H=∫(c·b−ν|c|²)−d0 while K=H−d0. Internal rotation cancels in eta_a, and the same pressure cancellation identities hold for joint density with all boundary terms retained. We use H rather than K to meet the requested C.

Split only to isolate the already targeted extreme part: J_r=J_mod+J_ext, j_ext=Z k h on advancing records, k=H/Z². Exactly j_ext=Z(h²+A h); zero off records. For eta>0,
    j_ext <= (1+eta) Z h² + Z A²/(4eta).
Normalize directly: w=(1+L²)^-1. Since w A²<=2a², the total normalized cross debit is at most a²E0/(2 eta ν). This is a finite explicit bound on the extreme cross part of dC/dt, not a new unproved pointwise source assumption. The moderate part contributes at most (a/2)(L+L²/2)/(1+L²), already closed.

## 3. Exact direct C storage differential inequality
For the common smooth gate x=eta_a/M², S=∫f_eps(x)>=0, A_f=∫x f_eps'(x)>=S,
    I=M^-2∫ f_eps'(x) Q_eta,a,
    B_gate=2L'(A_f−S)+ell_a'/M²∫r² f_eps'(x)+ν∫f_eps''(x)|∇x|²>=0,
    S'=I−2L'S−B_gate .
This is the same full signed source pressure/deformation/diffusion ledger; no separate pressure bounds. The gate error e<=eps E/ell_a<=eps E²/(2ν² M) yields ∫Ze²<=eps²E0^5/(20ν^5 Z0²). Define fixed beta>0, c_f=(1+eta)(1+beta)/(16ν³), Φ=c_f E S². Then exactly
    Φ'+(gamma+4L')Φ+2c_f E S B_gate=2c_f E S I,
    gamma Φ=(1+eta)(1+beta) Z S²/(16ν²).
Define R=(1+eta)Z[(1+beta)S²/(16ν²)+(1+1/beta)e²/(16ν²)−h²]>=0. Here h=0 off records and S bounds the sharp stock; this slack is not an independent viscosity reserve. With Y=w(J_ext+Φ)>=w J_ext we obtain
    Y' + 2 L L' w Y + w[R+4L'Φ+2c_f E S B_gate]
        <= 2c_f w E S I
           + w(1+eta)(1+1/beta) Z e²/(16ν²)
           + w Z A²/(4eta).
The last two terms have finite integrals from ONE energy identity, with explicit coefficients (a Young bound, not a second actual physical dissipation debit). All terms on left are nonnegative apart from derivative. The first is the requested record-coefficient damping, carried by the joint stock plus action; the rest retains exact normalizer and moving cutoff. Off-record time still enters S' and I, so future feeding is not silently discarded. No claim that dC/dL<=0 pointwise.
Explicit inverse-E factors in the source prefactor are harmless:
    E/M²<=E0/Z0²,
    E ell_a/M²=2ν²/M+4νa E(1+L)/M <= 2ν²/Z0+4νaE0/Z0,
as (1+L)e^-L<=1. The underlying field norms and pressure boundary, not the explicit coefficients, remain the analytic difficulty. The 1/E in m stays within jointly signed identities and exact mismatch; no E lower bound.
This direct coefficient budget is rigorous on smooth prefixes without introducing a different sufficiency hypothesis; it isolates the SAME signed high-sector source. Its accumulated positive excess above the retained damping is not yet bounded. Therefore C has not been proved uniformly bounded.

## 4. Low-positive-ν rank3 data, direct C test
Use archived accepted primary/half low-ν samples and the actual stage full action J_+ (an upper-type proxy for J_r, not a certified interval). For an exact smooth trajectory the endpoint lower estimate from Cauchy and full-J upper bound gives
    ν L_s²/[4 c(1+L_s²)] <= C(t) <= J_+(t)/(1+L_s²),
where L_s is log sampled maximum/Z0, c=E0−E(t). This follows because L_actual>=L_s, L²/(1+L²) increases and J_r<=J_+. Applied to numerical stage data this is endpoint arithmetic, not continuum error certification. If the sampled state is an actual advancing record, then (F−2L_s C)/(1+L_s²) lies between the displayed derivative interval bounds; continuous first-arrival time and between-output maxima are not certified. Full trajectory record F cannot be reconstructed by sparse trapezoid alone.
At t=.10, low-half L_s=.7696925763, F=.00145641433118, C interval .0007022621952 to .0007600637953 and conditional dC/dL interval .0001798408784 to .0002357171878. The derivative is still positive under this record interpretation, versus ~.00151045–.00153288 at .05. Thus strong weakening but no instantaneous monotone C brake, and no global statement. Both paired low states agree closely. The N256 continuation starts only from these accepted anchors, with stricter dt and spectral control, and is not included in this replay.
