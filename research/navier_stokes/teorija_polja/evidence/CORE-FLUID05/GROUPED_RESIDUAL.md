# Grouped full residual — exact scalar comparison (11 Dec 2026)

Source geometry and Fourier convention: PR #366, r3_picard.py, as documented in GAUSSIAN_GEOMETRY.md. A=1/5, nu=2/25, same original unforced solenoidal datum on R3. No new DNS or native Core invocation in this experiment.

For j>=0, H_j=A E|Z|^(j+1) [sqrt(4/3)+(pi/4)(2/3)^(j+1)] bounds the heat reference uniformly in time. Use rational upper bounds 7/6 and 11/14 and sqrt(2/pi)<4/5 for odd moments. The first pair's cross angular integral vanishes, and Cauchy-Schwarz bounds the angular mean norm by sqrt(4/3). This grouping is for the heat input, not a claimed cancellation in every nonlinear output. Propagate the tighter H through every Picard difference via the full binomial convolution inequalities and heat contraction. Keep all polynomial coefficients and all Fourier modes. No new heat-smoothing factors used here.

For e=u-p, use the existing conditional scalar inequality X'+delta nu D <= M² X/((1-delta)nu-X)+F with delta=1/100. On each interval integrate M² and F exactly; for barrier b=i nu/20, i=1..19, a=integral M²/((1-delta)nu-b), require 0<=a<1 and x<b. Gronwall with exp(a)<=1/(1-a) gives upper U=(x+integral F)/(1-a) rounded upward at grid 10^-12. Strict U<b certifies the step by first-contact. Choose the smallest successful bound; propagate without resetting. Failure is a limit of this scalar method, not singularity. PDE premise review and native integration remain required.

Actual local standalone Python runs (grouped_residual.py), same step 1/2000 and same scalar algorithm for both variants:

| Picard | original heat majorants | grouped + tighter odd moments |
|---|---:|---:|
| 0 | .0445 | .131 |
| 1 | .093 | .2115 |
| 2 | .116 | .238 |
| 3 | .1265 | .2445 |
| 4 | .131 | .243 |

At t=.1, p3 error upper decreases from .008577531955 to .000329771184; at t=.2 the grouped p3 error upper is .011207545474 and p4 is .007065757305. Same-order p3 horizon improvement 93.28%, not more than double. The older source-reported p4 target 39/320 is from a different scalar algorithm and not a controlled comparison.

Step refinement for grouped bounds, h=1/1000,1/2000,1/4000: p2 .237,.238,.2385; p3 .243,.2445,.245; p4 .242,.243,.244. All values are finite conditional accepted prefixes, not maximum lifetimes. Total 16 locally executed trials. No global proof, no actual small-data exit, no independently replayed upstream certificate, no claim of numerical convergence of the PDE.

Next: combine grouped moments with upstream heat-memory adapter in #366, then native Core audit, with same original data and preserved negative outcomes. This branch is a research proposal only; main and workflows remain unchanged.
