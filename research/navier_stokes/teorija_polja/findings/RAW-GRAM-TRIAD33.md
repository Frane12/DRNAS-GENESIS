# RAW-GRAM-TRIAD33 — continuous averaged Gram weight and cyclic helical triad cancellation

14.12.2026. Targeted continuation of GRAM-EXCHANGE32, MOMENT-GRAM31, CURL-DEFECT30, TERMINAL-HELICITY29, TERMINAL-TRIAD28, TERMINAL-FORCE27 and FIXED-HIT14. Smooth real solenoidal unforced Navier–Stokes on R³, ν>0, sufficient regularity/decay on smooth prefixes, physical L² and unitary Fourier. Normalized periodic Fourier–Galerkin tests separate. No bibliographic novelty claim; general R³ OPEN.

## 1. Exact signed Gram weight and its cut average

Write C=curl, A=C²=−Δ on solenoidal fields, N=Π(u×Cu), and x=σ|ξ| for signed curl eigenvalues. The positive measure dμ(x) is the pushforward of the helical energy measure |û_σ|² dξ (without a factor 1/2). For v=P_{>L}u, m_L=||v||², H_L=<v,Cv>, D_L=||Cv||², Y_L=m_L D_L−H_L². The polynomial Gram test field G_L=(m_L A−2H_L C+D_L)v has scalar multiplier

    g_L(x)=1_{|x|>L}∫_{|b|>L}(x−b)² dμ(b).

The full signed source is S_L=<G_L,N(u)>; GRAM32 and GRAM31 give Y_L'/2+ν(X_L+m_L R_L)=S_L, where X_L=D_L Q_L, Q_L=D_L−H_L²/m_L and R_L=||C(C−H_L/m_L)v||² (products extend at m_L=0). Use fixed B>0 and θ_B(r)=clip((r−B)/B,0,1). Tonelli gives

    gbar_B(x)=B⁻¹∫_B^{2B}g_L(x)dL=∫(x−b)² θ_B(min(|x|,|b|))dμ(b).
    Ybar_B=(1/2)∫∫(x−b)² θ_B(min(|x|,|b|))dμ(x)dμ(b).

This is a continuous scalar weight in x with no sharp-cut jump. It is not a single prescribed multiplier in time: μ is the actual time-dependent field measure. The exact averaged derivative follows by averaging the fixed-cut identities (equivalently differentiating the symmetric pair functional). With Gbar_B=B⁻¹∫G_L dL,

    Ybar_B'/2 + (ν/B)∫_B^{2B}(X_L+m_L R_L)dL = <Gbar_B,N(u)>.

No new viscosity budget. The weight vanishes for |x|≤B. For |x|≥2B it is exactly mbar x²−2Hbar x+Dbar, with the three moments computed against θ_B(|b|)dμ(b).

## 2. Exact cyclic helical coefficient (all three legs, including boundary)

For a closed noncollinear triad k1+k2+k3=0 with lengths p,q,r, signed eigenvalues x,y,z and helical vectors a,b,c (including their complex amplitudes), T=a·(b×c), with bilinear products. For any real scalar weight g on signed curl eigenvalues, define

    Δ_g(x,y,z)=g(x)(z−y)+g(y)(x−z)+g(z)(y−x).

The full weighted work equals c_F/6 times the sum over all ordered signed triples of Δ_g Re(T), integrated over two wavevectors, c_F=(2π)^(-3/2). On normalized T³ c_F is replaced by 1. Proof: symmetrizing the two inputs in Π(u×Cu) gives half the frequency difference, then averaging the three cyclic output choices gives 1/6. The test removes Leray. When enumerating each unordered triple once the six permutations cancel this factor; sign-reflected triples still included. Collinear nonzero modes yield zero projected work; the zero mode may be omitted for N with zero spatial mean (g_B(0)=0), but a nonzero constant velocity in periodic calculations needs its transport cancellation treated separately; all tests have zero mean. For N(P_{>M}u) paired with Gbar_B, M≤B, all contributing legs exceed M; one may restrict all three to that set.

When all three radii exceed 2B, Δ_gbar=mbar (y−x)(z−x)(z−y), since affine weights cancel by energy and helicity. At a fixed sharp cut L, all three >L give the same with m_L. For any scalar g, even across a sharp cut, Δ_g vanishes exactly when any two signed eigenvalues coincide. Quantitative near-equality may fail at a sharp jump; the averaged weight addresses this. This is a signed sum of the three legs, not zero individual N contributions.

Choose a common unit normal n=(k1×k2)/|k1×k2|, and h_σ(k)=(n×k/|k|+iσ n)/√2. Direct determinant expansion gives the unit triple factor

    T_unit=i |k1×k2| (x+y+z)/(2√2 p q r).

Phases in other helical gauges change T_unit but not its magnitude when amplitudes are transformed accordingly. For p≤q≤r, r−q≤p. If the two larger signs agree then |z−y|≤p and |T_unit|≤1 by the complex determinant bound; |Vandermonde*T_unit|≤4pqr. If their signs disagree, |x+y+z|≤2p, hence |T_unit|≤p/(√2 r), and |Vandermonde*T_unit|≤4√2 pqr (using r≥q≥p, |y−x|≤2q, |z−x|≤2r, |z−y|≤2r). Thus the interior coefficient relative to r³ has a small-leg factor p/r. This is a conservative analytic constant, not an optimal constant or decay of the complete convolution.

## 3. Averaged coefficient across the transition band

Let m_B=μ(|b|>B), D_B=∫_{|b|>B}b²dμ, W_r=(√m_B r+√D_B)². For |x|≤r, 0≤gbar(x)≤W_r. If the larger legs have the same sign, use |z−y|≤p and the identity Δ=(g(x)−g(y))(z−y)+(g(z)−g(y))(y−x). The averaged pair formula gives

    |gbar(z)−gbar(y)| ≤ 2√m_B √W_r p + W_r(p/B)1_{q<2B,r>B}.

Indeed the square difference is bounded by the first term using Cauchy, and θ_B is 1/B-Lipschitz; its difference is zero if both radii lie below B or above 2B. Multiply by |y−x|≤2q, use q√m_B≤√W_r and q<2B on the second term. Since |T_unit|≤1, |Δ T_unit|≤9p W_r. For opposite signs, |T_unit|≤p/(√2r) and the sum of the three frequency differences is ≤4r, so |Δ T_unit|≤2√2 p W_r. Consequently the uniform averaged bound is

    |K_B|=|Δ_gbar T_unit|≤9p(√m_B r+√D_B)².

It includes transition-band interactions, without assuming the boundary work vanishes. It is a pointwise coefficient bound before multiplication by the three actual amplitudes, not a bound for the whole time integral from energy alone. The complex phases and possible cross-triad reinforcement remain.

## 4. Uniform cut-averaged first-hit criterion without retrospective selection

Inherit all FIXED-HIT14, MEMORY26, TRIAD28, CURL-DEFECT30 and GRAM32 premises: one fixed smooth solution, hypothetical finite endpoint T*, fixed smooth initial s, first hits H_K(T_K)=h_*>0 independent of K, selected a_K with d_K=T_K−a_K=o(K^(−4/3)) and G_K(T_K;a_K)→0. Let B_K proportional to K^(4/9) with fixed dimensional references and output R_K proportional to K^(7/12). The low-input and low-output budget bounds of TRIAD28 are uniform for every fixed L in [B_K,2B_K]: L³d_K→0 uniformly, and d_K²R_K⁸/K²→0. Thus the high-high-high response norm tends to √(2h_*) uniformly over that band. FORCE27 and CURL-DEFECT30 imply ∫_{a_K}^{T_K} X_L ≥4νh_*/S²−o(1) uniformly in L (S=S1 S1/2 physical Sobolev constants). GRAM31 gives ∫_s^{T_K} S_L ≥ν∫_s^{T_K}X_L−Y_L(s)/2; Y_L(s)≤m_{>B_K}(s)D_{>B_K}(s)→0 uniformly. Therefore

    liminf_K ∫_s^{T_K} <Gbar_{B_K}, N(u)>dt ≥4ν²h_*/S².

GRAM32 bounds the cut-averaged absolute low-input contribution by a quantity tending to zero for a slowly growing M_K≤B_K/2, by the energy law and dominated convergence on the SAME fixed trajectory. In particular its signed average tends to zero, so

    liminf_K ∫_s^{T_K}<Gbar_{B_K},N(P_{>M_K}u)>dt ≥4ν²h_*/S².

This necessary lower bound is for the entire cut average, no retrospectively selected L is required. Strict upper gap excludes the hypothetical endpoint under inherited hypotheses. The all-growing-frequency source is still unbounded by this argument; pointwise coefficient suppression does not prove a uniform time-integral bound. No claim of global regularity.

## 5. Executed tests and negative controls

Verified all 16 manifest entries in the GRAM32 parent package and its ZIP CRC; verified the nested MOMENT31 checksum manifest. Ran 20,000 randomly generated closed geometric pairs ×8 helicity choices, 160,000 unit triple coefficient and cap checks, plus 160,000 artificial repeated-signed-value algebra controls (not independent NS fields). Max unit triple error 8.91913e−16; max sampled |V*T|/(pqr)=.9185585854 (analytic cap 4√2), max sampled |K_B|/(p W_r)=.6148945301 (analytic cap 9), max scaled quadratic reduction defect 7.1288e−15. Do not infer the sampled maxima are universal optimal constants.

Eight actual normalized periodic full retained Fourier–Galerkin RK4 configurations, same initial families as GRAM32, generic 41628, two_signed 41631, multiscale 41632, E0=1; matched 24³/32³ dt=.005 for all, 32³ dt=.0025 for generic and multiscale, ν=.02, T=.05, strict component 3|mode_i|<n mask. These are replay configurations, not new independent families or blind holdout. Panels (M,B)=(1,2),(1,3). Full retained field at every RK stage: 408 stages, 816 weight/source/ledger panel groups; actual cut interval lengths independently averaged and compared with θ(min) formula. Max weight defect 3.69482e−13, averaged Y integrated ledger residual 2.53059e−9; same-stage quadrature, not validated continuous-time enclosure. Max sampled Q4 edge fraction .000492802 (all pass .001 diagnostic). Spatial max averaged Y endpoint difference 4.68155e−5 and remaining integral difference 2.49815e−5 (multiscale); matched dt refinement max 2.11973e−10 and 1.49321e−9 respectively. No R³ DNS or native CORE dispatch. One extra replay after import-path-only modification gave identical reported metrics for generic24; one additional geometry replay likewise identical. Streaming exec unavailable, normal container calls executed.

Independent direct closed-triad enumeration on initial/final snapshots from the three 32³ dt=.005 runs. For tractability, restrict the diagnostic field to |k_i|≤4 (728 nonzero modes, not the full evolved field). Compare to FFT of that same diagnostic polynomial using full projected rotational N and test weights; no omitted-mode closure claim. For M=1, 35,484 unique closed wavevector triples above M per snapshot ×8 signs, 1,703,232 evaluations across six snapshots, 213,312 repeated signed eigenvalue checks; fixed L=2.5 and averaged B=2 both checked. Max direct-vs-FFT source error 4.44089e−16; max absolute Vandermonde reduction defect 3.97904e−13. Initial two_signed case source and absolute contributions vanish, so ratios undefined (JSON records zero placeholder). For nontrivial averaged snapshots, ratio of sum of absolute cyclic triad contributions to sum of absolute individual ordered-leg contributions ranges .207689–.501856; ratio |signed sum|/sum of absolute cyclic contributions ranges .008167–.810887. These quantify different cancellations; neither ratio is a universal small factor. At final two_signed state, averaged remaining source 1.49856822158, with all-three-above-2B component only .00001848792; transition triads dominate. Initial zero production is not an invariant of the full evolution. At final multiscale, averaged source 1.06752270763, all-three-above-2B component −.00000875026; initial average .12181282849. At final generic, average −.09366027739, interior −.00000176502. These are snapshot diagnostic sources, not full-field time integrals. Full-field averaged remaining integral on 32³ at B2,M1: generic fine −.0111368582004, two_signed .0392717636074, multiscale fine .0517434375512. At B3,M1: .00002304667862, .00011559767650, .01023161133907. No arbitrary-data or continuum certificate.

## 6. Reproduction and provenance

Initial main 2e7b10821626c111119974158a307d264324183a; preserve concurrent research and frozen negative HOLDOUT33 results. New module named GRAM-TRIAD33, distinct from HOLDOUT33. Autonomous selection of parameters, diagnostic cutoff and scalar seed. Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check33.py geometry, then python check33.py (or indices 0..7). On GitHub it imports unchanged sibling GRAM32/GRAM31/DEFECT30/FORCE27 solvers. In the local package extract parent_archive.zip to parent/ first; check32_parent.py is the unchanged GRAM32 source. Executed portable checker SHA256 ed6e2c430f557de7916514f9db2af9c633803379e49de1476db15b9ba15804a6; Git blob af659acf8679bb8875956e1d9e9a73898f5c5cdb; original executed code before import-only path update SHA256 731b10163030e03e7d733516da6cdcd1d209d5299ca7a6da6d2559b4292a22d8. Full local summary SHA256 7ddcda71351617dd8228c5b0e25218410366086946cbb2ed0a3523210a28dc80. Full local archive DRNAS_RAW_GRAM_TRIAD33_reprodukcija.zip SHA256 c600a67d6df4168ccebe8fe215623990627488de96dc212c72d8d966a820720b contains all histories and direct-triad replays, not uploaded as binary to repository. Next: use the continuous averaged weight to obtain a scale-localized, signed time-integral cap with actual high-frequency amplitudes; retain transition terms. R³ OPEN.
