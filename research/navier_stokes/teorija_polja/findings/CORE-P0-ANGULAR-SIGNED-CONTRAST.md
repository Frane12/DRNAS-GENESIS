# P0 — signed angular energy exchange, spectral contrast and joint centered gate
2026-12-16. Continuation of 10aab2d48e77ea2b6aa2c1800a8b8a04a234ef85 and 6d47a367a79eee410575bf226026a697b1e79221 on the separate research branch; uses centered Fourier bound of 979bbf6636b6ba22d0d3d788d59de1da3c9b697f. Smooth unforced R3 prefix; fixed spatial Fourier cut and rotation axis, fixed integer M>=1 within each interval. No bibliographic novelty claim.

## Exact decomposition: distinguish energy exchange and enstrophy production
A=-Delta, w=P_{>=2K}u, a=Pi_{M<=|m|<2M}w, b=w-a. All these projectors commute with A and Leray. e_j=||j||2²=2E_j, Y_j=||grad j||2², X_j=||Aj||2². On intervals with e_a,e_b>0 let mu_j=Y_j/e_j, V_j=X_j-Y_j²/e_j. Let N=B(w,w)=(w.grad)w. The high-only transfer into a is T=-<a,N>=<b,N>; angular selection removes B(a,a) paired with a, and divergence gives T=<b,B(a,a)+B(b,a)>. For v=u-w, define Nmix=B(v,v)+B(v,w)+B(w,v), F_j=-<j,Nmix>. These are exact projected energy equations of the *full* flow:
 E_a'=T+F_a-nu Y_a, E_b'=-T+F_b-nu Y_b.
The P0 high-only cubic enstrophy source H=-2<Aw,N> is exactly
 H=2(mu_a-mu_b)T+R_a+R_b,
 R_j=-2<(A-mu_j)j,N>.
Pressure disappears only in solenoidal pairings. Centered variance decomposition, with e=e_a+e_b, Y_h=Y_a+Y_b, mu=Y_h/e, V=X_h-Y_h²/e:
 V=V_a+V_b+(e_a e_b/e)(mu_a-mu_b)².
Thus transfer from lower to higher mean squared frequency raises the contrast contribution, but the within-band remainder can offset it. This is not a monotone cascade statement.

## Exact signed time/history bridge to P0
On a final ascent J=[s,t], Y=||grad u||2²>0, write g=(mu_a-mu_b)/Y, g_+=max(g,0), g_-=max(-g,0), Q=g_+ E_b+g_- E_a. On compact subintervals where e_a,e_b>0, integrate by parts using exact energy equations:
 int_J 2g T dt = 2Q(s)-2Q(t)
   +2 int_J (g_+' E_b+g_-' E_a)dt
   +2 int_J [g_+(F_b-nu Y_b)+g_-(F_a-nu Y_a)]dt.
The identity retains signed cancellations and automatically chooses the lower-mean-frequency donor for the positive contrast direction. For example, on a subinterval g>=0, g'<=0, F_b<=nu Y_b, the signed contrast work is bounded above by 2g(s)E_b(s). If these conditions fail, the actual terms identify the required recharging cost: positive growth of the contrast weight and mixed spatial donor supply. No assumption that the donor is monotonic. Degenerate vanishing component: pointwise contrast term is set to zero when T=0; the integration formula is only asserted on nonvanishing compact subintervals, no general endpoint control claimed. The full P0 signed B_n=int_J (H-2nu X)/Y also includes R_a+R_b and viscosity. Finiteness of the weighted positive history terms and centered remainder (with boundary control) would be sufficient to rule out the required harmonic record sum, but these history estimates remain open.

## Stronger joint angular/radial suppression
Use common mu and r_j=(A-mu)j, V_j^c=||r_j||2², V=V_a^c+V_b^c. Define eta=Y_b/Y_h, zeta=V_b^c/V, sigma=V/X_h, f=X_h/X; use zero for empty field. The individual centered variance V_j<=V_j^c, so previous continuum R3 Fourier bound ||j||inf<=C_A(Y_j V_j^c)^(1/4) applies. Center the total self production using <w,N>=0. Because <r_a,B(a,a)>=0 by angular selection,
 |H| <= 2 sqrt(V_b^c)||a||inf sqrt(Y_a)
       +2 sqrt(V)(||a||inf sqrt(Y_b)+||b||inf sqrt(Y_h)).
Here N=B(a,a)+B(a,b)+B(b,w), and each estimate uses the actual vector gradient in Cartesian coordinates. Thus
 |H| <= 2 C_A Y_h^(3/4) V^(3/4) [sqrt(zeta)+sqrt(eta)+(eta zeta)^(1/4)]
      <= 3 C_A Y_h^(3/4) V^(3/4) [sqrt(zeta)+sqrt(eta)].
Using the exact maximum of a x^(3/4)-2nu x and (sqrt(eta)+sqrt(zeta))^4<=4(eta+zeta)^2,
 (H-2nu X)_+ <= C nu^(-3) Y_h³ f³ sigma³ (eta+zeta)².
Together with the independent earlier bounds, after enlarging C,
 (H-2nu X)_+ <= C nu^(-3) Y_h³ f³ min(eta²,sigma³,sigma³(eta+zeta)²).
This is a genuine joint factor (not multiplication of two unrelated inequalities). It accounts for the fact that small angular complement enstrophy alone does not force its centered variance share to be small. For M chosen separately on each fixed record block, sufficient continuation criterion:
 sum_n [Y_n/(n+1)] int_J (Y_h/Y)^3 f³ min(eta²,sigma³,sigma³(eta+zeta)²) dD < infinity,
 dD=nu Y dt. From prior signed-clock lemma the sum must diverge at a hypothetical H1 blowup. No proof of this weighted summability or control of g' and F_j yet.

## Actually executed local symbolic controls (K=0)
a=(dy psi,-dx psi,0), psi=(x²-y²)exp(-q), b=(dy chi,-dx chi,0), chi=4xy(x²-y²)exp(-k q), q=x²+y²+z². Both Schwartz solenoidal, rotation modes ±2 and ±4 respectively. These are allowable smooth initial data for actual unforced local NS solutions; evaluating instantaneous nonlinear work, not claiming a simulated time path.
Python SymPy exact polynomial/Gaussian integration independently checked anti-symmetry of energy transfer and contrast formula for k=1,2,3; checked all forbidden cubic pairings and direct full H for k=1, plus exact variance decomposition. Results:
 k=1: mu_a=9, mu_b=13, T=32 sqrt(3) pi^(3/2)/243, H=0, R_a+R_b=8T.
 k=2: mu_a=9, mu_b=26, T=3 pi^(3/2)/64, H=-T, R_a+R_b=33T.
 k=3: mu_a=9, mu_b=39, T=96 sqrt(5) pi^(3/2)/15625, H=-(8/5)T, R_a+R_b=(292/5)T.
Replacing b by -b reverses T and H since only a,a,b triads contribute. Therefore neither the direction of exchange nor its enstrophy effect has a fixed universal sign; nonzero exchange may give exactly zero net H. Continuity in H^s of removing a low spatial cut as K->0 retains strict signs for sufficiently small K for k=2,3. No new DNS or native NEMESIS/NHC run in this step.
Reproduction: D(p,x,k)=diff(p,x)-2*k*x*p; build Gaussian polynomial amplitudes a,b. A_j=-sum D(D(j_i,x_l,k_j),x_l,k_j). For B(i,j) use sum i_l D(j_m,x_l,k_j), exponent k_i+k_j. Integrate monomials with exponent k using zero for odd power, otherwise product Gamma((n+1)/2)/k^((n+1)/2). H_a=-2< A_a,B(a,b)+B(b,a)>; H_b=-2<A_b,B(a,a)>; other pairings vanish. Compare with direct full cubic and R_j. This is exact symbolic algebra, not global PDE proof.

Next: on time-resolved fields measure g, Q, signed F_a/F_b, R_a/R_b, eta,zeta,sigma for actual fixed P0 record cuts; no inference from endpoint samples. GLOBAL R3 OPEN.
