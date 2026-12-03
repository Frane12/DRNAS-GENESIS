# R3 OSGOOD-SPECTRAL-TAIL02 — a full-tail proof obligation

A **draft arithmetic adapter, not an experiment or a new campaign**. Parent:
OSGOOD-BARRIER01, #202, exact head e5ea08a1e8191a0cf93c63ac57a2e1229601a038.
The parent has green exact-head CI, but independent analytic review and main
integration are still pending. No new registered worker or scheduler change;
native experiment NOT_RUN, actual source replay NOT_RUN, theorem UNKNOWN.
The adapter is deliberately incapable of promoting input labels into proof.
No existing certificate, time step, velocity field, or frequency is changed.

## Analytic reduction to review

On every existing smooth unforced finite-energy solenoidal R3 prefix, use the
same definitions as BARRIER01:
E=||u||_2^2/2, Z=||omega||_2^2/2, S=sym grad u, D=||grad omega||_2^2,
P=int omega^T S omega, E'=-2 nu Z, Z'=P-nu D. On the nonzero part let
Z*=nu^4/E0, s=(E0-E)/E0, L=1+log(1+Z/Z*). Then ds/dt=2 nu Z/E0 and
d(log L)/dt=(P-nu D)/[(Z+Z*)L].

For an instantaneous sharp ball cutoff K>0 in the unitary R3 Fourier transform
write S=S_lo+S_hi, where S_lo=P_{|xi|<=K}S and S_hi is its **entire**
complement. Both P_lo=int omega^T S_lo omega and P_hi use the FULL omega:
P=P_lo+P_hi, with signs retained. This is an instantaneous estimate, so
differentiating a moving cutoff is not required. Orthogonal projection gives
||S||_2^2=Z and |S_hat(xi)|_F^2=|xi|^2 |u_hat(xi)|^2/2 by solenoidality.
Cauchy-Schwarz in the Fourier integral over the full ball gives

    ||S_lo||_infty <= min(K^(3/2)*sqrt(Z)/(sqrt(6)*pi),
                          K^(5/2)*sqrt(E)/(sqrt(10)*pi)).

Here the matrix pointwise Frobenius norm is used. The constants follow from
(2 pi)^(-3) int_ball 1 = K^3/(6 pi^2) and
(2 pi)^(-3) int_ball |xi|^2 = K^5/(10 pi^2).
Use either certified cutoff:

    K_Z^3=(nu/E0)^2 (Z+Z*) L^2,
    K_E^5=(nu/E0)^2 (Z+Z*)^2 L^2/E,
    K=max(K_Z,K_E).

Because the two estimates are alternatives, the larger cutoff is valid:
for K_Z use sqrt(Z/(Z+Z*))<=1, and for K_E use the energy bound directly.
The resulting low part satisfies

    |P_lo|/[(Z+Z*)L] <= (ds/dt)/(sqrt(6)*pi).

Thus the total absolute low-strain exposure in this **normalized clock**
is at most 1/(sqrt(6)*pi) < 1/7 on any smooth prefix, independent of the
future norm or final time. This does not bound the high-strain part.

Define H=||S_hi||_2^2, so 0<=H<=Z. Keep the signed high contribution as the
primary open obligation:

    sup_T int_0^T (P_hi-nu D)/[(Z+Z*) L] dt <= B(u0,nu).

This is sufficient for log L(T)<=log L(0)+1/7+B. It is not established by
defining the future integral. For an explicit stronger, nonnegative
alternative, Holder and interpolation give

    P_hi <= sqrt(H) ||omega||_4^2
         <= sqrt(H) (2Z)^(1/4) C_S^(3/2) D^(3/4).

The safe homogeneous R3 Sobolev constant C_S=4/sqrt(3) is inherited from
the elementary estimate in ORCH16 (apply the scalar estimate to |omega|,
then use |grad |omega||<=|grad omega|). For a>=0,

    sup_{D>=0} (a D^(3/4)-nu D)=27 a^4/(256 nu^3).

For a>0, letting r=4 nu D^(1/4)/a, the exact nonnegative gap is
a^4/(256 nu^3) (r-3)^2(r^2+2r+3). With the above C_S this yields

    P_hi-nu D <= 32 Z H^2/nu^3.

Integrate in s to obtain the explicit whole-prefix estimate

    log L(T)-log L(0)
      <= 1/7 + 16 int_0^s(T) H^2/[Z* (Z+Z*) L] ds.

Uniform finiteness of the remaining integral from u0 and nu would close
the BARRIER01 continuation argument. Its premise for arbitrary data
remains UNKNOWN. All frequencies are retained; the estimate allocates
the entire viscous D to the high-strain contribution. A smaller cutoff
is safe for the low bound but may worsen the tail. A continuum analytic
review is still required; no new regularity result is claimed.

## Adversarial obstruction

For a fixed nonzero smooth compact solenoidal datum, consider the inherited
fixed-energy concentration u_q(x)=q^3 u(q^2 x), fixed nu. Then
E_q=E0, Z_q=q^4 Z, L_q=O(log q). At the initial time,
K_Z=O(q^(4/3) (log q)^(2/3)) and K_E=O(q^(8/5) (log q)^(2/5)).
Consequently K/q^2 -> 0. Rescaling the full Fourier norm and absolute
continuity of the integral gives H_q/Z_q -> 1. Thus the normalized
nonnegative tail integrand is asymptotic to Z_q/(Z* L_q) and diverges.
No pointwise upper bound on this integrand depending only on E0 and nu
can hold across all data. This does NOT refute a time-integrated bound
for a single solution, or one depending on the full initial datum;
it identifies why a signed/temporal argument is essential.

## Arithmetic adapter and regression

For a hypothetical entire clock slab with uniform E_upper and Z_lower,
use the rational L_lower=1+2 floor(log2(1+Z_lower/Z*))/3 (log 2>2/3).
Choose the largest dyadic K satisfying either exact cubic or quintic
bound. Uniform low bound follows from the same argument. A certified upper
H_upper of the full Fourier strain complement at exactly this K would
bound the high occupation over the whole slab and every subprefix.
A ledger starts at s=0; rejects gaps, overlap/reset, a smaller-than-allowed
energy upper, negative norms, invalid cutoffs, finite-grid tails and T3.
Its digest binds viscosity, initial energy, and numeric inputs; it is NOT
source authentication. The adapter returns arithmetic bounds only and
always emits UNKNOWN for uniform tails/universal regularity.

Local rational fixtures (not new native decisions or physical simulations):
162 dyadic cutoff comparisons (72 strictly improved over K_Z alone),
45 exact Young gap comparisons, four dyadic NS dilation controls, nine
negative controls. Run python research/challenges/ns_osgood_spectral_tail02.py.
The PR-only CI checks the adapter arithmetic, not a worker or proof.
Before registration/any new native experiment: independent continuum
review, integrate compatible parent #202, and extend the existing
orchestrator/typed receipt replay to bind full continuous R3 spectral
tail/clock inputs to their actual pinned source and certificate SHA256.
Do not start a parallel research campaign or promote to NHC.
