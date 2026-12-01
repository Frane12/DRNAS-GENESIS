# GRAND06 — rational spectral storage and global pressure-Hessian interval (R3)

Parent GRAND05 #162, research CI 46702714509 succeeded 3/3 at 12a2826281aace2e3673e235ff77e840491de203. The general integration check was still running when the branch was selected. Preserve all 92 previous jets and the exact winner Phi=2f^2. Add two new compact solenoidal polynomial profiles at five concentration scales and both velocity signs (20 additional jets). These are new profile holdouts for this finite comparison, not evidence of arbitrary-data coverage or independent blind replication. No periodic-to-R3 transfer.

## Bounded rational spectral feedback

Use E=||u||_2^2/2, Z=||omega||_2^2/2, D=||grad omega||_2^2, f=2Z^2/(E D) in [0,1] under the parent premises. Define
    psi(f)=f^k/[s+(1-s)f^k], k in {1,2,3,4,8}, s>0.
Then psi in [0,1] and
    psi'=s k f^(k-1) f'/[s+(1-s)f^k]^2.
The parent winner is k=2, s=1, a=2, b=c=0. Test Phi=a psi+b r+c psi r with the pressure state r below. Its full derivative is
    Phi'=(a+c r)psi'+(b+c psi)r'.
Oscillation width is at most |a|+|b|+|c| since all three basis values lie in [0,1]. No free time-varying coefficient or omitted derivative.

## Nonlocal pressure-Hessian information without assuming its sign

Let A=grad u, S=(A+A^T)/2, H=Hess p, and define the scalar source R=tr(A^2)=-Delta p and B(x)=|A|_F^2. In whole space use the decaying pressure determined by the Poisson equation. Define X=int R^2, Y=int B^2, C=int R B. Pointwise |R|<=B, so X<=Y, and r=X/(X+Y) is in [0,1/2] for nonzero smooth data with Y>0.

Plancherel with the full Hessian Frobenius norm gives the exact nonlocal identity
    ||H||_2^2 = ||Delta p||_2^2 = X,
    ||H-(tr H)I/3||_2^2 = 2 X/3.
Indeed the multiplier xi_i xi_j/|xi|^2 has summed square one, apart from the null measure zero frequency. No artificial pressure or force is added. This identity does not recover the sign of a local Hessian contraction.

For unforced incompressible NS at nu=1,
    (partial_t+u.grad)A = -A^2-H+Delta A.
The spatial integrals of scalar material transport vanish. Compute the exact local parts
    x0=4 int R tr[A(Delta A-A^2)],
    y0=4 int B A:(Delta A-A^2).
Then X'=x0-4 int R A:H and Y'=y0-4 int B A:H, using H symmetric. Because tr A=0 the trace part of H does not contribute. The quotient rule yields
    r'=(Y x0-X y0)/(X+Y)^2
         -4 int (Y R-X B) A:H/(X+Y)^2.
If M is an outward bound for ||A||_infinity in Frobenius norm, Cauchy-Schwarz gives the pressure half-width
    w = 4 M sqrt[(2X/3)(Y^2 X+X^2 Y-2XYC)]/(X+Y)^2.
Hence r' is in [center-w,center+w]. We round the square root upward using the exact rational ORCH23 root certificate. M is a conservative coefficient absolute-sum bound for the compact polynomial fields, not a sampled maximum. Full tensor-factor integrals independently replay the Poisson identity, Cauchy and diffusion integration by parts. All pressure frequencies enter the L2 identity. This is a pressure-Hessian norm interval, not exact inversion of its tensor field, and does not establish a favorable pressure sign.

## Finite tests and proof limits

Preserve the GRAND05 winner exactly on all 92 old cases; the entire old panel is reused development data. Add 12 fresh and 8 fresh stress cases from two additional profiles, which cannot enter training selection. Compare 376 candidates, including 300 pressure-coupled or pressure-dependent rows, using upper bounds on required kappa=max(0,(Z'/(1+Z)-Phi')/Z). Archive both lower and upper endpoints. Outside training, lower>cap means definite violation of this candidate at that jet; upper>cap with lower<=cap is UNKNOWN due to the pressure interval, not a counterexample. Both endpoints are independently replayed. Native CORE tests frozen minimizers, strict-better UNSAT, certain violations, unresolved intervals and all-panel certified/not-refuted pools with SHA256-bound evidence. Reject altered endpoints, missing pressure width, changed local derivative and coefficient tampering.

If the actual signed inequality Z'/(1+Z)-Phi'<=kappa Z holds on every smooth prefix for the given datum with finite endpoint-independent kappa, E'=-2Z gives the conditional continuation bound with the storage oscillation width. The campaign tests exact initial jets only. Neither passing finitely many jets nor a finite catalog UNSAT proves or disproves global regularity. Independent analysis of the inherited smoothness/continuation premises, uniform nonlocal trajectory control and all R3 data remains open. No CDCL fallback, extra schedule, theorem-memory promotion or main merge. GRAND05 and its predecessors must be integrated with protections; ORCH25 memory/controller unchanged.
