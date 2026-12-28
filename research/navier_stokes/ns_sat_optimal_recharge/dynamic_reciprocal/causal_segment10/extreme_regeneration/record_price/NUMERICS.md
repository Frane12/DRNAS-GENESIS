# Finite checks on periodic fields

These are periodic volume means. None tests the analytic compactness limit on ℝ³. No new trajectory has been accepted or extrapolated. Constants from the whole-space theorem are not fitted to the samples.

## Reproduction

From this directory use Python with assertions on, NumPy and SciPy as in the [page-235 guide](../page235/REPRODUCE.md).

~~~sh
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python check.py
python readback.py
~~~

The first command does the dimension and rational scalar checks, evaluates the analytic periodic obstruction and reads [the seed samples](samples.json). The second rechecks the saved rows against their source histories. It checks all three gate velocities by complex-step differentiation, reconstructs the signed account from the entropy tangent, and integrates with weights derived independently from the first three polynomial moments on every pair of intervals.

To regenerate in a disposable checkout, use the two N48/N64 state caches produced by the two calls to **evolve.py** in the [earlier guide](../page235/REPRODUCE.md), and the three [first-doubling release ZIPs](../../NEMESIS_REFINED_FIRST_DOUBLING_PUBLIC_RELEASE.md) in one directory named by the shell variable **base**. No private attachment is needed.

~~~sh
python check.py "$base"
python archive.py "$base"
python readback.py
~~~

## Seed 35

The 60 evaluations cover N48 with quadrature sizes 64, 96, 128 and N64 with sizes 90, 128. Each has two time steps and six times from 0 to 0.4. The running maximum uses every stored integrator step. The flag for active growth only describes a sampled contact with positive instantaneous tangent.

For the total production the maximum difference between the direct pairing and $-4\langle\det S\rangle$ was $5.56\cdot10^{-17}$ or less. The angular density via the projected derivative and the cross product agreed to $5.43\cdot10^{-20}$. With the high vector V of the proof, the maximum difference between the direct pairing and spatial integration by parts using the polar derivative was **0.000006729** to four significant figures. Nonpolynomial clipping is sensitive to spatial quadrature.

At time 0.4, half step, the N64 / M128 calculation gives $X=1.04749$, $P=0.267141$, high work $0.0135393$, low work $0.253602$, $D_{r,F_s}=0.000531675$ and $D_{a,F_s}=0.000302345$. Early growth can be dominated by the part with a finite asymptotic allowance. There is no complete record doubling here.

## Archived first doubling

[All measured values](archive.json) use 15 nodes per lane at $\nu=10^{-8}$ with every release ZIP and state hash verified. The padded lattice sizes are 144 × 108 × 216 on N320 and 160 × 120 × 240 on N352, with physical frequency strides (3,4,2). All 45 samples are at the archived native record within $10^{-9}$ in full Z and have positive native tangent. The threshold velocity uses that branch of the running maximum rule. Sampled contacts do not certify every intervening time.

Use the original page-235 low tensor at multiplier 1 throughout, with no middle subtraction. The three tests are the combined heat threshold $F_c$ with **chosen** $b_1=b_2=b/4$, the threshold H, and $F_s$ from the [signed note](SIGNED.md). All use the original b. Retain $\beta=1/4$ for the first two, $\beta=1/(4\sqrt L)$ for the third. The JSON key Q stores the instantaneous signed integrand in each row and its integral in each summary. The key price stores the conservative square cost $A_*$, including the low tensor cross term and division by $\beta$. It is never subtracted as a credit.

The direct tangent is computed on the archived Fourier support with $\dot u=-\mathbb P_{\rm retained}G+\nu\Delta u$, where the dot here denotes the ordinary time derivative. Its enstrophy pairing is checked against the prior Z tangent. Recompute $G_t=(u_t\cdot\nabla)u+(u\cdot\nabla)u_t$. The independent entropy derivative is
$$
 E_t^{\rm grid}=\langle e\cdot G_t\,(\log((g+b)/(F+b)))_+\rangle-v_F .
$$
The integral of the full flux rate minus this tangent is the integrated **projection and spatial defect**, which includes collocation errors. The integral of the tangent minus the endpoint change is the **time defect**, which also includes time-stepping and sampling effects. Their sum recovers the combined defect. Neither is an interval error certificate.

### Signed integrals and defects

All columns except the indicated trapezoid use Simpson on the same sparse times. The column $v$ is subtracted in Q. The weighted column integrates $Q_*'/L$.

| Lane | Gate | Q | Trapezoid Q | Weighted | $v$ | Projection and spatial | Time | Combined |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| N320 | heat | −1.712649 | −1.707654 | −1.452003 | 1.982478 | +0.000626 | −0.000126 | +0.000501 |
| N320 half | heat | −1.712649 | −1.707654 | −1.452003 | 1.982478 | +0.000626 | −0.000126 | +0.000501 |
| N352 | heat | −1.712677 | −1.707394 | −1.451945 | 1.982400 | +0.001754 | +0.000005 | +0.001759 |
| N320 | H | −2.543747 | −2.503351 | −2.396200 | 2.697266 | −0.000878 | −0.010978 | −0.011855 |
| N320 half | H | −2.543747 | −2.503351 | −2.396200 | 2.697266 | −0.000878 | −0.010978 | −0.011855 |
| N352 | H | −2.543478 | −2.503100 | −2.395942 | 2.697238 | +0.002428 | −0.010889 | −0.008461 |
| N320 | Fs | −2.569893 | −2.553659 | −2.385249 | 2.758905 | +0.007369 | +0.007652 | +0.015021 |
| N320 half | Fs | −2.569893 | −2.553659 | −2.385249 | 2.758905 | +0.007369 | +0.007652 | +0.015021 |
| N352 | Fs | −2.570525 | −2.554183 | −2.385826 | 2.758973 | +0.003132 | +0.007607 | +0.010739 |

The pre-motion signed integrals $Q_*+\int v_F$ are positive for all three choices on the primary lane (about 0.270, 0.154 and 0.189). The negative corrected values reflect the threshold motion. The first sampled empty receiving sets occur at 0.060, 0.035 and 0.040 respectively on all three lanes. Entropy endpoint changes are approximately −1.337, −2.297 and −2.297. Even the smallest integrated conservative price exceeds $10^{11}$. The observed signs do not give a small bound for the complete paid right side. No dense intervening signs, continuum upper or future activation count follow from these values.
