# PRESSURE-BAND-DIVCURL03 — log-free source endpoint and instantaneous tail-adaptive localization

Inactive pre-admission analytic adapter for #153, stacked on #270 exact head aa51dcf4094630416adf6b08bb0f86a84888e199 (dedicated 47536953189 and common 47536953191 success). No new PDE experiment, new native decision or official worker activation. No changes to the main ledger, scheduler, prior certificates or registry. Domain: unforced classical incompressible NS, R3, constant nu>0, smooth sufficiently decaying finite-energy solenoidal data and compact smooth prefixes. All estimates are analytic derivations pending independent review; no literature-wide novelty claim. The conditional terminal implication inherits the unreviewed continuum premises of LOCK23/24.

## 1. Div-curl cancellation removes the logarithmic loss

Retain the complete normalized pressure p=sum_ij T_ij(u_i u_j) with T_ij=R_i R_j, self-adjoint on L2. Use m=|u|, n=u/m where m>0, g=n.grad m, G=||grad u||2², E0=||u(t0)||2²/2. For a fixed band [L,2L], B_L(m)=(min(m,2L)^2-L²)/(2m) on m>L and zero otherwise. The signed work against any admissible pressure component q is Bwork_L[q]=int B_L(m) q g. As in #269, B_L(m)/m<=3/8 on m>L. Define the Lipschitz primitive Phi_L by Phi_L'=B_L(m)/m, Phi_L=0 below L. Then the exact scalar f_L=B_L(m)g=u.grad Phi_L(m). Incompressibility is essential.

The established Coifman-Lions-Meyer-Semmes div-curl lemma, with conjugate exponents 6 and 6/5, yields ||f_L||_H1 <= C ||u||6 ||grad Phi_L(m)||_(6/5). Here H1 is the real Hardy space, not the Sobolev space H^1. Let A={m>L}, a=int_A m²/(2E0), d=int_{m>L/2}|grad m|²/G (zero datum handled separately). By Sobolev and Holder,
 ||u||6 <= C sqrt(G),
 ||grad Phi_L(m)||_(6/5) <= (3/8)|A|^(1/3) (int_A |grad m|²)^(1/2),
 |A| <= 2E0 a/L².
Thus ||f_L||_H1 <= C (E0 a/L²)^(1/3) sqrt(d) G.

For any source threshold mu>0 at this instant, F_lo,ij=u_i u_j 1_(m<=mu), p_lo=sum T_ij F_lo,ij. Since F_lo in L2 and L∞ and ||F_lo,ij||∞<=mu², f_L in L2 on smooth bounded prefixes, L2 self-adjointness gives int p_lo f_L=sum int F_lo,ij T_ij f_L. Standard Calderon-Zygmund H1-to-L1 boundedness (equivalently L∞-to-BMO and Hardy-BMO duality) yields
 ** |Bwork_L[p_lo]| <= C mu² (E0/L²)^(1/3) a^(1/3) sqrt(d) G. **
No L∞ bound on the pressure itself, no derivative of the source indicator, no truncation of the solenoidal factor u in the div-curl argument. The full pressure decomposition is exact.

References: Coifman, Lions, Meyer and Semmes, Compensated compactness and Hardy spaces, J. Math. Pures Appl. 72 (1993), 247–286; Lemarie-Rieusset, A remark on the div-curl lemma, https://math.maths.univ-evry.fr/lemarie/publi/112_divcurl.pdf, Theorem 1; standard CZ endpoint theory. The arithmetic replay does not verify these theorems.

Set U*=nu³/E0, ell*=E0/nu², z=L/U*>=1. The fixed threshold mu0=U* z^(1/3) gives |Bwork_L[p_lo]|<=C nu⁴/E0 G, removing the sqrt(3+ceil(log2 z)) loss of #270. At z=2^72 the formula for the cutoff is sqrt(75) times larger (constants in the two inequalities need not agree). For fixed mu0 the extra a^(1/3)sqrt(d) can be retained; both fractions are <=1 and tend to zero on any fixed smooth slice as L goes to infinity. Dominated convergence using int G finite gives vanishing normalized low-source work over an entire finite prefix as L goes to infinity, without requiring a terminal energy convergence rate.

## 2. Instantaneous tail-adaptive threshold and radius

If a=0 or d=0, the band work vanishes at this instant since f_L=0; skip the decomposition. Otherwise choose mu=mu0 a^(-1/6)d^(-1/4), possibly greater than L. This choice depends only on the current exact field, not a future norm. The low-source bound above remains C nu⁴/E0 G. A source threshold larger than L is permitted: on the target band the contact part of the high-source pressure is -(m²/3)1_(m>mu), a function solely of m, and its integrated work still vanishes exactly using a Lipschitz speed primitive and div u=0. If the high-source energy is zero, all remaining high pressure is zero and no radius is needed.

Otherwise set h=int_{m>mu}m²/(2E0)>0. Keep the full high-source pressure with the same smooth radial cutoff chi(|x-y|/R) as #270. Its separated far part satisfies ||grad p_far||∞<=C E0 h/R⁴, including the derivative of the cutoff. The band vector primitive j=J_L(m)n has 0<=J_L<=m²/6 1_A. For m>L, m<=2(m-L/2)_+. Sobolev applied to (m-L/2)_+ and Holder on A give
 ||j||1<=C |A|^(2/3) ||(m-L/2)_+||6² <= C (E0 a/L²)^(2/3) d G.
Hence
 ** |Bwork_L[p_far]| <= C E0^(5/3) h a^(2/3) d R^(-4)L^(-4/3) G. **
Choose R0=ell* z^(-1/3) and R=R0 h^(1/4) a^(1/6) d^(1/4). All fractions lie in [0,1]; the radius never exceeds R0. The coefficient is again C nu⁴/E0. There are no temporal derivatives of mu or R: these are estimates of scalar pairings on individual time slices of the unchanged full NS momentum, not an evolution equation for a moving filtered velocity. Measurability follows from the energy and gradient integrals with measurable thresholds; the pressure pairing may be defined by the exact source decomposition and limiting smooth spatial cutoffs. The remainder contains every source with m(y)>mu(t,L), distance <=2R(t,L) of targets with m(x)>L, except the exactly canceled contact work. No assumption of a unique center or vortex.

## 3. What is and is not closed

For each fixed L the removed terms' absolute time integrals are at most C nu⁴/E0 int G. Since int_(t_L)^T G ->0 for a hypothetical finite maximal smooth time and first level-hitting times t_L->T, the independently unaudited LOCK23/24 necessary pressure-band lower bound implies a strictly positive liminf of the normalized signed *remaining* near work. Vanishing along any unbounded sequence of L would contradict that premise and suffice for continuation. It is not shown to vanish.

A dimensional critical-core model (NOT an actual trajectory): if J_L and J_mu are comparable to E0/z while d is comparable to one, then mu/U* scales z^(1/2), R/ell* scales z^(-3/4). These scalings require the stated tail assumptions (e.g. no competing high-speed mass); they are not conclusions for arbitrary solutions. The critical length nu/L is ell*/z, still smaller than R by z^(1/4). A core with speed of order L can remain above mu, so the proposed lemma does not rule out self-similar critical recharge. Algebraic negative controls show that arbitrarily increasing a fixed threshold exponent or decreasing a fixed radius exponent above 1/3 cannot retain the same ordinary-energy coefficient by these bounds. This is a failure of these inequalities, not a PDE counterexample.

External challenge: Alpoge–Buckmaster repo main ad53419de079eb8f95f60313473374624a348546 checked 2026-12-05, lean/NOTICE explicitly states no certificate supplied; no actual profile/trajectory reproduced. Status CLAIMED/PENDING, not a proven counterexample for f=0. No forced/fractional or T3 inference. The conditional scaling test above remains compatible with critical concentration.

Typed proposed obligation, INACTIVE: R3-PRESSURE-BAND-DIVCURL03-ADAPTIVE-NEAR-SIGNED-RECHARGE. Premises: independently reviewed LOCK23/24 and the above exact endpoint inequalities. Conclusion sought: uniform depletion of remaining positive signed near recharge on the SAME actual R3 solution across unbounded bands; UNKNOWN. Admission requires reviewed integration, existing native CORE selection and independent model/proof audit and NHC. No new native solver/experiment here.

## 4. Arithmetic pre-admission evidence

Locally executed Python Fraction replay: 2064 band fixtures, 567 normalization fixtures, 70875 adaptive exponent cases, 96 critical scaling controls, 64 adverse exponent controls. Source SHA256 c8fb68fd91ce258e443e03eaaa301d946e5ca48e719c233667231faff034840c. These are arithmetic tests including non-unit energy and viscosity, not trajectory data, verification of the CLMS theorem, a native certificate or independent mathematical audit. The CI is a PR-only arithmetic check, not a parallel research campaign. Status analytic_review=PENDING; native_CORE=NOT_RUN; universal_regularity=UNKNOWN.
