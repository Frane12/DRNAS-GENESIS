# ORCH09 — dyadic near-zero residual, R3 only

Research continuation of ORCH08 (#136, tested head
f2d9a58c5ee231c755d379a82413217174acf71a). No change to the PDE,
Fourier normalization, initial packet construction or all-frequency
bootstrap argument. No periodic-domain inference.

## Sharper same-axis convolution estimate

For a directed pair (i,k) sharing axial coordinate d, let
L=max(L_i,L_k), r=L_k/L, A=1+delta, delta=2^(-2j).
The independent packet frequencies eta,zeta have axial marginals
bounded by 2/L_i and 2/L_k. Conditioning on the smaller-scale
frequency, the normalized sum s=(eta_d+zeta_d)/L has a density
bounded by 2. Thus for any measurable E, Pr(s in E)<=2|E|.

The solenoidal polarization gives |a_i(eta) dot zeta|<=3 delta L_k
and also <=A|eta+zeta|. Since |eta+zeta|>=L |s|, the ratio by
|eta+zeta| is bounded by min(A,3 delta r/|s|) almost everywhere.
Split the entire output space into |s|<=delta, shells
2^ell delta<|s|<=2^(ell+1) delta for ell=0,...,2j-1,
and |s|>1. No mode or near-zero region is omitted.

The inner part contributes at most 4 delta A. Each shell union has
length 2*2^ell delta, probability <=4*2^ell delta and ratio
<=3r/2^ell, so contributes <=12 delta r. The outer region has
probability <=1 and ratio <=3 delta r. Summing:

    E[ratio] <= delta [4 A + (24 j + 3) r].

Multiplying by the second polarization bound A and the ORCH08 heat
integral T_ik gives an upper bound on the same-axis directed full
nonlinear defect. Use its minimum with the old valid bound.
For different axial directions retain the entire ORCH08 bound.
Sum ALL directed entries (including self entries and low frequencies).
The new same-axis estimate is O(delta log(1/delta)), improving the
previous O(sqrt(delta)) estimate without assuming any phase cancellation.
It also applies to same-axis packets at equal scale, regardless of
whether their transverse polarization choices differ.

## Improved rational exponential bound

The positive atanh series gives
ln(2)>2(1/3+1/81+1/1215)>69/100.
Thus k=ceil(100 J/(69 a)) gives exp(J/a)<=2^k.
This replaces the conservative 3/2 multiplier from ORCH08;
the exact J upper bound is unchanged. Choose epsilon=b/(4*2^k)
and require strict b-2^k(epsilon+F)>0 and a+b<1.

## Paired and negative tests

Replay each archived ORCH08 parameter formula independently, compare
the original 56-row catalog with the dyadic-only improvement and with
the joint improvement. Add a finite catalog of broader supports and
alternative scale separations. Native CORE chooses and improves
candidates using certified one-hot CNF selection; a separate search
maximizes transverse width while preserving the previous best radius.
A third query checks equal-scale reference admissibility. Every native
selection is independently audited and SHA256-bound to the rows,
CNF and certificate. Negative tests reject missing pair, foreign T3,
understated power, false admission and zeroed residual; strict equality
at the bootstrap boundary fails. Independent exact arithmetic replay
uses normalized marginal lengths and rational cross multiplication.

The analytic result is a sufficient inequality, conditional on the
ORCH07/08 premises and continuation argument, not a proof of universal
regularity. Equal-scale same-axis packets can be special (including
a sum equivalent to a single packet); passing this case cannot imply
generic crossed-direction overlap. Strong crossed and generic broad
spectra may still fail. The finite catalog optimality and UNSAT are
restricted to this catalog and these inequalities. No existing
certificates are changed, no NHC theorem promotion.
