# EXTREME RECORD CLOSURE — joint energy normalization without an E lower bound
24 Dec 2026. **Exact partial simplification, NOT closure of unrestricted high-sector feeding.** Only extreme low-positive-viscosity rank3 is targeted in the numerical readout.

## 1. Extreme action, not the already closed moderate term
From FINAL-SUPERQUADRATIC-CLOSURE.md use rho=log(M_p/M_p(0)), M_p=max EZ, N=M_p/E, gamma=νZ/E. On advancing product records k=(H-νZ²/(2E))/Z²>0 and rho'=2kZ. Fix a>0 from initial data and ν once, A=a(1+rho), h=(k-A)_+. Zero h and k off advancing records for the following action formula. The extreme remainder in J_p is
    j_ext=Z k h = Z(h²+A h).
The second equality also holds when h=0. It is not Z h² alone. Fix η>0. The cross contribution has the rigorous quadratic energy budget via Young:
    j_ext <= (1+η)Z h² + Z A²/(4η),
    ∫_0^t Z A²/(4η) <= E0 a²(1+rho(t))²/(4ην).
Only the ONE true energy identity E'=-νZ is used; no other sink is claimed. This closes the extreme cross term at the requested quadratic level without controlling h or a time interval. No assertion that this upper charge is small in actual fields.

## 2. Fivefold exact combined decay coefficient and explicit 1/E removal
Let ell_a=2ν²N/E+4νaN(1+rho), chi_a=|u×omega|²−ell_a|omega|², eta_a=chi_a+(u·omega)². Keep the ORIGINAL mismatch d>=0 from the existing B ledger. On advancing records h<=[S_B,a/(4ν)-d/Z²]_+<=S_C,a/(4ν). Use the common stock eta_a to cancel the internal rotation BEFORE gating. For Huber f_eps and x=eta_a/N² define S=∫f_eps(x)>=0, A_f=∫x f_eps'(x)>=S,
    I=N^-2∫ f_eps'(x) Q_eta,a,
    L=2(rho'+gamma)(A_f-S) + ell_a'/N² ∫ r² f_eps'(x)
        +ν∫ f_eps''(x)|∇x|² >=0.
The exact signed full NS identity is S'=I−2(rho'+gamma)S−L. The signed Q_eta,a retains pressure, deformation, amplitude mixed diffusion and all other terms; no independent component is removed. Use the already proved smooth gate estimate 0<=S_C,a-S<=e=eps E/ell_a. Since ell_a>=2ν²N/E, e<=eps E³/(2ν²M_p). For beta>0,
    h² <= (1+beta)(S/(4ν))² + (1+1/beta)e²/(16ν²).
The difference of the right side and h² is nonnegative, retains the mismatch effect, and is not new physical viscosity.

Set C_f=(1+η)(1+beta)/(80ν³), Φ=C_f E S². The exact product rule yields
    Φ' + (5gamma+4rho')Φ + 2 C_f E S L = 2 C_f E S I.
The factor FIVE is not five copies of dissipation: E' contributes gamma; differentiation of S² and its exact normalization contributes 4gamma. In particular
    5gamma Φ = (1+η)(1+beta) Z S²/(16ν²)
without ANY positive lower bound on E. The remaining 4rho'Φ is retained as a favorable record-normalization term. Define slack
    R=(1+η)Z[(1+beta)S²/(16ν²)+(1+1/beta)e²/(16ν²)−h²]>=0.
Combine just once, using section 1:
    Φ' + j_ext + R +4rho'Φ + 2C_f E S L
       <= 2C_f E S I + (1+η)(1+1/beta) Z e²/(16ν²) + Z A²/(4η).
(The Young slack from section 1 is also nonnegative and could be retained.) This retains the complete joint signed source and all cutoff/normalization signs. The coefficient of Φ is one fifth of the same stock coefficient using only the E derivative to pay action; no physical dissipation has been spent twice.

Approximation bill even when E approaches zero:
    ∫ Z e² <= eps² E0^7/(28ν^5 M_p(0)^2).
Proof e²<=eps² E^6/(4ν^4 M_p(0)^2) and ∫ Z E^6=(E0^7-E(t)^7)/(7ν). This strengthens the finite gate bill in the previous ledger and requires no bound on 1/E.

For the cutoff itself the potentially dangerous explicit denominator cancels in the source prefactor:
    E/N²=E³/M_p²,
    E ell_a/N² = [2ν² E+4νa E²(1+rho)]/M_p.
Because M_p=M_p(0) exp(rho), rho>=0, (1+rho)e^-rho<=1, these coefficients are uniformly bounded by initial data only; they tend to zero when E does (with fixed positive M_p(0)). The ell_a' term is favorable since ell_a'>=0; leave it on the left rather than spend it or bound its magnitude. Thus no explicit positive-order inverse power of E need be introduced in this ledger. This does NOT bound S or the nonlinear field norms entering I. In particular integrating gamma itself gives log(E0/E), not a bounded number automatically. Do not infer E(T-)>0 from finite E0.

The remaining signed source is just 2C_f E S I after the above cancellations. To conclude O(1+rho²) one must actually bound its accumulated positive excess net of the retained R,4rho'Φ and L. The derivation has paid the cross term and eliminated the explicit inverse-energy coefficients; it does not assign a sign to the remaining nonlinear source or replace the open condition by a claimed new proof. A fixed-energy, arbitrary-concentration family is distinct from repeated feeding on one fixed solution.

## 3. Scalar check on accepted low-positive-viscosity rank3
ν=67/116700; both accepted N192 lanes end at t=.10, energy ratio E0/E = 1.000344173 (not an assumption for future E). At both fixed thresholds a=16ν/E0 and a=256ν/E0 the direct and rewritten elliptic cutoff coefficients agree to relative 4e-16 or better in the nine sampled accepted states. The 5gamma payment equals its rewritten dissipative-clock expression to machine precision using a diagnostic representative S=4νh (not the measured field stock; this check validates factor algebra only). Young slack nonnegative in every row. Do not infer continuum trajectory convergence, or numerical closure, from this algebraic replay. The actual field/chronological check is separately archived; the endpoint positive pressure and stretching still feed the critical excess despite growing viscosity.

## 4. Status
Exact: the extreme cross action is O(1+rho²), the common stock cancels internal rotation, the coefficient five and all explicit inverse-E cancellations are valid for smooth prefixes and positive ν. Open: the unrestricted joint signed interior source after these rebates. No global proof, no assumed E lower bound, no new theory, no numerical extrapolation.
