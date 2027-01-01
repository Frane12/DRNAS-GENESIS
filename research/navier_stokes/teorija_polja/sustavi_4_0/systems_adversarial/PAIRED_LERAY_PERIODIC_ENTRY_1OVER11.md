# Pair-preserving Leray estimate and adaptive error tube: periodic amplitude 1/11

Independent replay from e0dbd1d of the same three-axis periodic family u0=A(sin y,sin z,sin x−cos x sin y), nu=1/10, no forcing. Full mean-zero, real solenoidal T³. All Fourier residual modes of the analytic second-Picard approximant from 5412cad remain unchanged. Global smoothness proven for the indexed periodic classes only; not a general R³ theorem. 3/4 D3 untouched.

## 1. Sharpened self/mixed bounds from the physical Leray projection

Reference: Hui Zhang and Qi Liu, *An Explicit Global Existence Radius for Navier–Stokes in the Lei–Lin Space*, [arXiv:2612.05338v1](https://arxiv.org/html/2612.05338v1), §2 (in particular their paired two-frequency estimate and non-strict integrated estimate). The paper is written on R³; below only the pointwise symbol estimate is applied to a lattice sum, not their continuum strictness argument.

Let a,b be complex Fourier coefficients at p,q, real data has a(-p)=conj a(p), divergence free p·a=q·b=0. At output direction e=(p+q)/|p+q|, P_e=I−e⊗e. The projected symmetrized symbol divided by output frequency magnitude is S_e=( (e·a)P_e b+(e·b)P_e a )/2 (up to factor i). By triangle inequality and Cauchy–Schwarz on the two nonnegative pairs (|e·a|,|P_e a|) and (|P_e b|,|e·b|), 2|S_e|<=|a||b|. At zero output use symbol zero. This uses all 3 components and the exact pressure projection, not a componentwise estimate. Thus ||B(w,w)||_{-1}<=0.5||w||_0²<=0.5 ED, and ||B(v,w)+B(w,v)||_{-1}<=V||w||_0<=V sqrt(ED). The mixed term is counted ONCE.

The stronger pointwise paired bound in Zhang–Liu's Proposition 3 is
0.5 ( |S_{p+q}(a,b)|+|S_{p−q}(a,conj b)| ) <= C_* W(p,q) |a||b|,
C_*=2/(3 sqrt(3)), W=0.5 (|p|/|q|+|q|/|p|).
It applies to all nonzero real directions p,q, including lattice points, and complex perpendicular coefficient vectors. In the discrete quadratic convolution, triangle inequality, swapping p,q, and the bijection q→−q give the sum of the left side over (p,q). Mean-zero omits q=0,p=0; zero output symbol zero. The RHS double sum factors exactly: sum W|a||b|=||w||_{-1}||w||_1. Hence ||B(w,w)||_{-1}<= C_* ED. No continuum equality-set/null-sphere claim is needed on T³; we use only a strict entry criterion. The separate mixed term retains the simpler previous symmetrized bound V sqrt(ED); we do NOT apply the paired coefficient to mixed X^0 products.

Use rational C≥C_*: 2/5 or 77/200. For the latter, (77/200)^2=5929/40000 >=4/27 since 5929*27=160083>160000. The half-only run uses C=1/2 without requiring the paired estimate. Strict terminal X^-1(u)<nu/C implies X'+(nu−C X)Y<=0, hence X nonincreasing, integral Y finite on every finite interval and glatki continuation as in e0dbd1d. No claim at the endpoint without strict inequality. Direct small-data threshold already exceeds the old nu; so the original A=1/20 result remains valid but its dynamic proof is stronger than necessary once this new norm inequality is used. At A=1/12 or 1/11 initial X=(3+1/sqrt(2))|A| exceeds even nu/(77/200), so those certificates actually use time-evolution.

## 2. Updated residual bootstrap

Same analytically exact v=v1+v2, ||res||_{-1} upper R, V=||v||_0, E=||w||_{-1}, D=||w||_1. New estimate
E'+nu D <= R+V sqrt(ED)+C ED.
For E<=eta and beta>0 with nu−C eta−beta>=d0>0, Young V sqrt(ED)<=beta D+V² E/(4 beta), giving E'+d0 D<= R+V² E/(4 beta). Preserve d0 to establish continuation and never charge it to a new dissipation budget. On dt slab c=V_upper²/(4 beta), recurrence E_next<= (E_prev+dt R_upper)/(1−dt c). The exact Fourier residual construction, interval enclosure and integer arithmetic from e0dbd1d are unchanged.

Fixed bootstrap tests use d0=.005 and constant eta. Adaptive trial uses E_j^upper from the previous confirmed slab, eta_j=E_j^upper+.002, beta_j=nu−ceil(C eta_j)−.001, where ceil uses exact fixed-point outward rounding. Require beta_j>0, E_next<eta_j. Thus positive damping retained >=.001 for every slab. Parameters are fixed once the arithmetic calculation for each slab is made, not altered by the actual unknown solution. The proof first confirms unperturbed bounds then for any initial perturbation radius r verifies E_next+K_next r<eta_j for all slabs, K_j product of recurrence amplification ratios with outward rounding. Code chooses r <= half the minimum of all per-slab slacks divided by K_next, and half the terminal slack divided by K_T. This is a genuine uniform neighborhood for arbitrary glatke mean-zero solenoidal perturbations; not a claim for a single realizable trajectory only.

## 3. Exact replays, independent of the original report

| Uniform Amax | symbol self coefficient | T | entry upper | strict threshold | certified perturbation radius at least | result |
|---|---:|---:|---:|---:|---:|---|
| 3/40 | 1/2 | 6 | .187813273 | .2 | .00111566 | PASS |
| 2/25 | 1/2 | 7 | .195399390 | .2 | .00004552 | PASS |
| 1/12 | 2/5 | 5 | .234948201 | .25 | .00188725 | PASS |
| 1/11 fixed bootstrap | 77/200 | 6 | .263814312 | 20/77 | 0 | UNKNOWN |
| 1/11 adaptive bootstrap | 77/200 | 6 | .254525153 | 20/77 | .00019867 | PASS |
| 1/10 adaptive | 77/200 | 7 | .314218872 | 20/77 | 0 | UNKNOWN |
| 1/10 adaptive | 77/200 | 8 | .324447757 | 20/77 | 0 | UNKNOWN |

All displayed uppers rounded upward, radii downward. Exact outputs with integer numerators /10^24 in JSON. Adaptive 1/11 entry numerator=254525152158499806536946; conservative strict threshold floor(10^24*20/77)=259740259740259740259740; maximum verified E=.04095023082098295, K_T≈4.77212714546, radius numerator=198672928294449514742, tube upper numerator=255473244632681534967716. So even at Amax the additional perturbations permitted, no fixed Fourier support. The 1/12 certification admits a wider tube. 1/11 is ~81.8% higher amplitude than 1/20. Other failures including 1/9 are merely non-certification by this approximant, NOT irregularity. The A=1 delayed-growth jet not reached. Original exact initial jet remains Z=1, Z'=0, Z''=303/400.

Reproduce with node paired_entry_fixed.js and node paired_entry_adaptive.js. Raw outputs paired_entry_fixed.json, paired_entry_adaptive.json. Decisions BigInt with outward rounding; display only floating decimal approximations. This is auditable arithmetic plus an analytic proof, not a formal Lean kernel verification. GLOBAL REGULARITY — OPEN.
