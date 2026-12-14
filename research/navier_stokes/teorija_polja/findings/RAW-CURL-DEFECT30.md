# RAW-CURL-DEFECT30 — optimal signed curl defect from full NS

14.12.2026. Follow-up to TERMINAL-HELICITY29, TERMINAL-TRIAD28, TERMINAL-FORCE27 and FIXED-HIT14. Smooth real solenoidal unforced NS on R³, ν>0, sufficient regularity/decay, physical L². Periodic Galerkin checks separate. No bibliographic novelty claim; general R³ OPEN.

## Exact shifted curl and optimal mean
C=curl, A=−Δ=C² on solenoidal fields, N=Π(u×Cu), M_j=<u,C^j u>, M0=2E, M1=signed helicity, D=M2=||∇u||². Let spatially constant λ(t), z=(C−λ)u. Then N=Π(u×z) and full NS gives
z_t+(u·∇)z=(z·∇)u−λΠ(u×z)+νΔz−λ' u.
For M0>0 the unique minimizer of ||Cu−λu||² is λ*=M1/M0; Q*=D−M1²/M0. Because <z,u>=0 and <z,Π(u×z)>=0,
(Q*)'/2=∫ z·S(u)z−ν||∇z||².
In fact ∫z·S(u)z=∫ω·S(u)ω for any spatially constant λ: both mixed and u-u terms integrate to zero using div u=div ω=0 and (u·∇)u=∇(|u|²/2)−u×ω. This is not a new sign or suppressed stretching law. M0'=-2νD, M1'=-2νM3, so λ*'=-2ν(M3−λ*D)/M0. In the signed curl spectral probability measure at x=σ|ξ| weighted by |û_σ|²/M0, λ* is mean, Q*/M0 is variance and λ*'=-2νCov(x,x²), not universally signed. Pure signed single-shell periodic fields are exact Beltrami heat solutions; no nonzero L²(R³) field has support on a sphere of measure zero.

## Fixed high sector and low input
For fixed L, v=P_{>L}u, F_L=P_{>L}(N(u)−N(v)), M_j^H=<v,C^jv>, λ_H=M1^H/M0^H when M0^H>0, z_H=(C−λ_H)v, Q_H=||z_H||². The full high equation is v_t=P_{>L}N(v)+F_L−νAv. Exact:
Q_H'/2=∫ z_H·S(v)z_H−ν||∇z_H||²+I_LH,
I_LH=<(C−λ_H)z_H,F_L>,
λ_H'=(2/M0^H)[<z_H,F_L>−ν(M3^H−λ_H D_H)].
High self energy and helicity cancel; its defect production equals its enstrophy production. Low-input direct terminal impulse may vanish under TRIAD28's selected windows, but I_LH cannot therefore be dropped: low modes reorganize high modes along the path. No cut-motion derivative, since each L is fixed within the window. At v=0 define Q_H=0 and use force bounds directly.

## Terminal cap without a prescribed shell
TRIAD28 B(F)=∫_a^T∫ r/(r²+K²)(1−exp(−2ν(T−a)r²))|Fhat|², F=P_{>R}N(v). Since w_K/r≤r^(−1/2), N(v)=Π(v×z_H), duality of homogeneous H^(1/2)→L³ (constant S1/2), Hölder and H¹→L⁶ (constant S1) give
||Λ^(−1/2)Π(v×z_H)||₂≤S1/2||v×z_H||_(3/2)≤S1/2 S1 sqrt(D_H Q_H).
Therefore B(F)≤(S1/2 S1)²∫D_H Q_H dt = (S1/2 S1)²∫D_H²(1−ρ_H²)dt, with ρ_H=M1^H/sqrt(M0^H D_H). Independently r/(r²+K²)≤1/(2K) gives B(F)≤(1/(2K))∫||v||∞²Q_H dt. Take the minimum with earlier caps, not another viscosity budget. The checker uses this latter bound with Fourier l¹ envelope, not physical Sobolev constants substituted onto normalized T³. Inherit FIXED-HIT14 and TRIAD28: hypothetical finite strong endpoint gives liminf B(F)≥4νh_*, hence liminf∫D_H Q_H≥4νh_*/(S1/2 S1)² on the selected first-hit windows. A strict upper gap excludes that endpoint; it has not been proved. A bounded Q_H along those windows would suffice by ∫D finite and absolute continuity. Energy alone bounds ∫D and ∫Q_H, not ∫D_H Q_H or sup Q_H. No unconditional closure.

## Opposite-helicity generation
E_−=||P_−u||²/2, E_−'=<P_−u,N(u)>−ν||∇P_−u||². For initially positive-only u0, E_−(0)=E_−'(0)=0, E_−''(0)=||P_−N(u0)||²; E_−(t)=t²||P_−N(u0)||²/2+O(t³) on sufficiently smooth prefixes. Single signed shell has zero source, but same sign over multiple radii is not invariant in ordinary NS. Analogous formula for any fixed initially empty orthogonal Fourier complement commuting with Δ. Not a general monotonicity statement.

## Executed tests
13 actual periodic retained Galerkin RK4 integrations, normalized T³, ν=.02, T=.05, dealiasing 3|mode_i|<n. 5 initial fields: previous HELICITY29 pure positive shell, pure positive narrow band, mixed shell, generic seed41628; additional pure positive wide band seed41630 on 1≤r²≤9. E0=1. Grids 24³ and 32³ dt=.005 for all five; 32³ dt=.0025 for narrow, wide, generic. L=1.5, R=2, K=2,4,8,16,32,64, windows a=0,.025,.04. Same-stage RK4 quadrature. 3918 stage/cut and 234 window/cut bounds pass. Max force coefficient defect 2.22478e−16; full Q' 2.88658e−14, high Q' 3.19744e−14; λ' defect 5.99867e−15; production identity 3.74212e−16; self transfer 1.05471e−15; helicity derivative 9.99201e−15. Max integrated Q ledger error full 1.69806e−10, high 1.70238e−10. Max sampled Q4 edge fraction 1.6718685e−6. Spatial 24→32 maximum absolute final full Q difference 1.94008e−8; time .005→.0025 on 32³ max 3.34739e−10.
Representative 32³ K8 a=.025: B triple high narrow 2.747378342e−7, wide 3.575383569e−6, generic 2.816957468e−5 (fine dt); mixed 3.193347776e−5 (dt .005); pure shell 1.209102873e−35 (roundoff). Maximum nontrivial integrated B/cap .000276390 (roundoff-scale shell excluded); cap deliberately loose. Final global Q*/D shell ~6.42e−32, narrow .0020910997242, wide .0628888056237, mixed .9987361951823, generic .9962831427090. Narrow and wide relative defect increases despite decreasing energy. Fine E_−(.05)=3.288543043e−6 narrow, 5.457904872e−5 wide; E_−(.0025)/(dt²||P_−N(u0)||²/2)=.9992379566 and .9991766873. I_LH>1e−12 in 67 and <−1e−12 in 79 of 173 sampled states, including repeated/refined cases. Wide fine final I_LH=.0163888451, self production=.0418704910, viscosity=.0383550219, Q_H'=.0398086284. No automatic coherence. Not validated continuous time/space enclosure, arbitrary data or R³ certificate. No native CORE dispatch or proof-ledger admission.

## Reproduction
Executed check30.py SHA256 a4679ffaeacd8279e201251e18d54a376457eed1e6acf14f63aa1db3d761c844; original parent27.py SHA256 f0dfbe1641c06cd16776bc96d1ede5e7cb79d558e0ac43d6823fbc6edc4135ed reused from FORCE27. Run OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python check30.py (or indices 0..12). Local full ZIP DRNAS_RAW_CURL_DEFECT30_reprodukcija.zip SHA256 8e8dc74e750abd989d66789248566e831d33671778128139ace2eae18f18d81f; contains mathematical note, checker, parent, 13 full JSON files, logs, checksum manifest. ZIP CRC pass. Choices autonomous. Next target: uniform bound on actual D_H Q_H or signed defect production plus low/high injection. R³ OPEN.
