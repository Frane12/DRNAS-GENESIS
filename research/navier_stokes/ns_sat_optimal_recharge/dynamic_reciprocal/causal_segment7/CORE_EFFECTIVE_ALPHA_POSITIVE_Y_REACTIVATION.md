# CORE effective growth exponent: exact adverse configurations and genuine positive-Y reactivation

Conventions agree with raw user Y=P−νA=Z′/2,Z=||∇u||². On Y>0, α_eff=ZY′/(2Y²), q=Y/Z^(3/2), J_rate=Y²/Z³. Define undivided F=ZY′−3Y². Then EXACT
   q′=F/Z^(5/2)=Y²/Z^(5/2)(2α_eff−3),
   J_rate′=2Y F/Z⁴=2Y³/Z⁴(2α_eff−3),
   F′=ZY″−4YY′.
At Y=0 do not form α; J_rate derivative zero when smooth and q raw derivative well-defined. A positive simple reentry Y=0,Y′>0 produces large α on positive side; below we establish stronger reactivation while Y strictly positive.

## 1. Exact active NS configuration α>3/2, and no finite universal upper independent of u0
True periodic 2D3C shear (exact full PDE): advector i b e1 at (0,3,0), passive i C_j e3 at (1,3j,0), conjugate negatives; b=1,C0=a=5,C1=d=1 initially, others zero. All generated edges retained. U=54,Z=88,A=412,B=3508,P=90,GA=990. Exact complete edge recurrence gives
   P′=936−1800ν, A′=2(990−3508ν),
   Y=90−412ν, Y′=936−3780ν+7016ν².
At ν=1/100, Y=85.88,Y′=898.9016,F=56977.2176>0, α≈5.3626661>3/2. Strict q and J_rate growth on actual nonzero short smooth interval (same fluid). At ν*=90/412, Y=0 but Y′=445.06777…>0; as ν↑ν* from below, α→+∞ with actual active initial record. No division at endpoint Y=0. Tiny genuine 3D pressure perturb and compact R³ localization preserve any desired finite strict α threshold at positive Y. Absolute fixed ν version by amplitude-time scaling u→s u(s t), ν→sν (α invariant); no data-independent α upper from ν alone.

## 2. Exact full 3D pressure seed with positive Y″
Use periodic
   B(x,y,z)=(3 sin z, sin x, sin y+sin x cos y−cos 2x sin y).
Full Leray projected temporal jets U1=N−νLU, U2=B(U1,U)+B(U,U1)−νLU1, U3=B(U2,U)+2B(U1,U1)+B(U,U2)−νLU2 (bilinear projected convection), retain every generated mode. For imaginary Fourier coefficients real signed vectors, exact rational convolution in companion checker. Weighted Fourier dot=<∇.,∇.>. Then
   Z=<U,U>,Y=<U,U1>,Y′=<U1,U1>+<U,U2>,Y″=3<U1,U2>+<U,U3>.
At ν=0 exact Z=29/4,Y=1/8,Y′=111/16,Y″=3/4,F=201/4,F′=63/32; generated supports 14,38,114,312.
At ν=1/1000 exact Z=29/4,Y=449/4000,Y′=2772731/400000,Y″=587606837/10^9,F=803487187/16000000,F′=4591036083/4e9; supports 14,42,118,312. Thus true pressure-bearing 3D seed has Y′,Y″>0 for all sufficiently small common positive ν. Nonzero pressure from full 3D mixed wavevectors, not a pressure-free shear ansatz.

## 3. Actual R³ reactivation α below→above 3/2 while Y>0, via true separated packet compatibility
Need a second seed A with Y>0,F<0. Explicit Euler shear snapshot A=(sin y,0,sin(x−3 sin y)), at ν=0 from exact Euler phase transport U=1,Z=1+t²/4, t=3 gives Z=13/4,Y=3/4,Y′=1/4,F=−7/8<0. Smooth dependence of instantaneous polynomial PDE jets on ν yields strict Y>0,F<0 for all sufficiently small ν>0. No forced Euler trajectory after snapshot; use it ONLY as a smooth field, then full viscous NS. Choose same positive ν as B so both strict signs hold.

Both periodic seeds give genuine compact smooth real solenoidal R³ profiles with strict signs. For clarity rigorous finite-jet localization: approximate analytic A by finite Fourier truncation in sufficiently high Sobolev (strict signs stable). For any finite vector polynomial v with mean-zero periodic vector potential V, choose real compact smooth envelope f with arbitrarily flat core and small relative transition; u_L=curl(f(x/L)V(x))=f v+O(L^-1) in normalized Sobolev. Fourier finite packet interactions of derivatives and Leray div converge under frequency rescaling to periodic symbols on nonzero center modes; at zero interaction output, divergence factor vanishes, so no artificial projection singularity. For all finite time jets U1..U3, homogeneous terms multiply f^d to leading normalized order; pressure projections retained in every convolution. Quadratic/cubic/quartic/quintic contractions normalized by L³ carry ∫f^d, d≤5, approximating common core volume as transition fraction→0. Dominated convergence using smooth envelope Fourier tails and finite centers proves signs preserved for large finite L. Choose fixed compact A,B thus obtained, with true pressure-bearing B, Y_A>0,F_A<0,Y′_B>0,Y″_B>0. All derivatives refer to actual full NS jets at these compact data.

Now for each sufficiently large integer N take N mutually distant translated copies of fixed A and one spatially scaled B_λ=λB(λ(x−x0)), viscosity unchanged. At t0 (and finite jets) moment additivity is exact in limit pair separation→∞:
  each cross bilinear product of translated profiles/jets tends zero in high Sobolev by density of compact functions and translation invariance of Leray. Inductively U1..U3 cross residuals tend zero; dot contractions converge to sums. For fixed N and λ in compact interval, convergence uniform by compactness of scaled profile family in high Sobolev; choose separations after N. Thus no false local pressure truncation, despite separated supports.
Parabolic scaling gives Z_Bλ=λ Z_B, Y_Bλ=λ³Y_B,Y′_Bλ=λ⁵Y′_B,Y″_Bλ=λ⁷Y″_B. Let λ=(N s)^(1/5), s in fixed compact positive interval. For the actual summed initial field, choose separation errors negligible, then as N→∞
   Z/N→Z_A, Y/N→Y_A,
   Y′/N→Y′_A+sY′_B,
   F/N²→F_A+s Z_A Y′_B,
   F′/N² = Z_A s λ² Y″_B+O(1)+o(λ²) >0 uniformly on compact s interval around s0=−F_A/(Z_A Y′_B)>0.
Pick fixed s_−<s0<s_+, then for sufficiently large FINITE N and sufficiently distant translations, exact actual F(s_−)<0<F(s_+), actual Y>0, F′>0 uniformly. The fields depend continuously on s; IVT gives exact true compact solenoidal R³ datum at F=0 with Y>0,F′>0. It has real pressure from B (choose support disjoint at t0, and local Poisson source cannot be cancelled by remote disjoint supports). By smooth local NS existence and continuous dependence, choose actual neighboring parameter with F(0)<0 arbitrarily close to zero and keep Y>0,F′>c>0 over a genuine short physical interval; F therefore crosses from negative into positive on SAME unchanged solution. On both sides q>0 and J_rate>0; q′ and J_rate′ change from negative to positive. Hence α crosses 3/2 upward without using a zero denominator. No reset, no independent time samples interpreted as history. This is a rigorous existence construction with data-dependent finite time and IVT; no explicit root decimal or long duration claimed.

## 4. No universal |Y|/Z^(3/2) bound from only U0,ν
Take fixed compact pressure-bearing profile v with Y_v>0 (section1 localization) at fixed positive ν. Scale v_λ=λv(λx); U→U_v/λ,Z→λZ_v,Y→λ³Y_v. Add disjoint compact low packet with amplitude chosen EXACT total U*=fixed. Z,Y additive at t0 since P pressure projection cancels against Lu and convection local. Low packet moments O(1), so
    q=Y/Z^(3/2) ~ λ^(3/2) Y_v/Z_v^(3/2) →∞
on actual active initial record, with FIXED U*,ν. Pressure genuine, local smooth evolution. This refutes a universal q bound depending only energy and viscosity, not bounds depending on complete initial u0 or cumulative memory. α invariant under parabolic spatial scaling (Z λ,Y′ λ⁵,Y² λ⁶) and amplitude-time scaling with ν (Z s²,Y′ s⁴,Y² s⁶). No family across different data implies same-data divergence.

## 5. Scope and regularity
Previous exact repeated quartic histories are NOT evidence of α reactivation; numerical alpha scans of those five initial profiles had at most one threshold downcrossing, no subsequent positive-Y upcrossing in scanned finite horizon. New separated-packet construction proves actual local reactivation independently. The proposed universal α≤3/2 or monotonic q/J_rate is false. A cumulative bound may still hold for each initial field; all witnesses local/finite, no fixed-data infinite path or singularity established. No additional J_E/A or 3/4 D3 debit.
