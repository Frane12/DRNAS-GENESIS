# Independent exact Gaussian witness: full pressure D′ and compatibility

26 Dec 2026. **Exact local NS derivative proof, not a global regularity result.** One real smooth Schwartz solenoidal R³ field, viscosity ν>0. Here H=A/Z³ (not earlier dimensionless invariant H_inv) and D_new=(log H)′; strictly one may log H/H(0). Do not confuse D_new with the earlier covariance net C_N−νV. All moment derivatives computed at the actual initial field via full true NS; the corresponding prescribed dilation is only a kinematic comparison, not a putative numerical solution. Preserve all prior J_E/A and physical ¾D3.

## 1. Exact Gaussian moments and first derivative mismatch

Let g=e^(-|x|²/2), f=(x(1−y²), y(x²−1)+zx², −yx²), u=βg f (β>0), L=−Δ, N=−𝓟(u·∇u), G_j=<N,L^j u>, P=G_1, G_A=G_2. The polynomial satisfies div f=x²−y²=x·f, so div(g f)=0. All integrations by parts justified by Schwartz data; pressure receiver projection drops because L^j u solenoidal, not because pressure zero.

For polynomial h, D_i^g h=∂_i h−x_i h, L^g h=−Σ_i(D_i^g)^2 h. Thus ∂_i(g h)=g D_i^g h and the derivative/moment computations reduce to polynomials. For independent Gaussian integrals
    ∫ x_1^(2a1)x_2^(2a2)x_3^(2a3)e^(-b|x|²)dx
    =(π/b)^(3/2)∏_i (2a_i−1)!!/(2b)^a_i,
odd component moments zero. Exact rational contractions independently computed by companion script (no sampled quadrature):

Quadratic moments divided by β²π^(3/2):
    U=||u||²: 3/2;
    Z=||∇u||²: 23/4;
    A=||Lu||²: 241/8;
    B=||∇Lu||²: 3105/16;
    C4=||L²u||²: 46827/32.

Cubic moments divided by β³(2π/3)^(3/2):
    P: 4/27; G_A: 32/27; G_B=G_3: 176/27.
Here C4 is evaluated exactly for this initial Schwartz field, not a uniform future assumption. Independent Z=<u,Lu>=||∇u||² and B=<Lu,L²u>=||∇Lu||² checked.

Compare the assigned pure dilation u_q(x,t)=β q u_*(qx), u_*=g f, q(0)=1, q′=κq³. It would have U∝q^-1,Z∝q,A∝q³,B∝q⁵. Energy law U′=−2νZ requires κ=2ν Z*/U*=23ν/3. Set s=β(2/3)^(3/2)/ν. Matching Z′=2P−2νA to assigned κ Z at q=1 requires
    s=2817/8=(313/6)(27/4),
    β=(313/6)(27/4)(3/2)^(3/2)ν.
At this calibration actual normalized Z′/(νβ²π^(3/2))=529/12=Z′req/(νβ²π^(3/2)), while
    A′NS/(νβ²π^(3/2))=10717/24,
    A′req/(νβ²π^(3/2))=5543/8,
    A′NS−A′req=−739 νβ²π^(3/2)/3.
Thus assigned profile meets both energy and enstrophy laws but fails at A′ (already first true nonlinear higher moment). It also fails B′: B′NS/(νβ²π^(3/2))=79871/48 versus B′req=119025/16 in same normalization. By dilation scaling at all hypothetical q the A′ defect multiplies by q⁵, and D_new of actual instantaneous NS vector at that shape multiplies by q². This does NOT mean actual trajectory follows the assigned dilation.

For general amplitude s (at initial field, not future times):
    D_new/ν = 102828/5543 − (11360/149661)s.
Active initial enstrophy increase Z′>0 iff s>6507/32, and D_new<0 iff s>694089/2840. At calibrated s=2817/8, D_new/ν=−5912/723 exactly. The assigned dilation has D_new=0 identically; actual derivative mismatch above is precisely A D_new, not a separate source or dissipation.

## 2. Full pressure in true second derivative: exact analytic computation

A′=2G_A−2νB, Z′=2P−2νA, B′=2G_B−2νC4. The actual second log derivative is
    D_new′ = A″/A−(A′/A)^2−3Z″/Z+3(Z′/Z)^2
            =2G_A′/A−6P′/Z −2νB′/A +6νA′/Z −(A′/A)^2+3(Z′/Z)^2.
Neither G_A′ nor P′ may be evaluated with pressure dropped inside u_t. Direct true law N_t=−𝓟(u_t·∇u+u·∇u_t), u_t=N−νLu. Integrating derivatives onto the quadratic test yields an exact alternative that retains the full pressure:

For C=u·∇u, define K_j=−(Du)ᵀ L^j u + (u·∇)L^j u−L^j C. Since test derivative u_t is solenoidal and L self-adjoint,
    G_j′ = <u_t,K_j> = −<𝓟 C,K_j> −ν<Lu,K_j>.
This follows by differentiating G_j=−<C,L^j u>, moving the transport derivative by div u=0, and moving L^j by integration by parts. The outer K_j is not assumed solenoidal. The projected inner product is essential.

At β=1, C and both K_j (j=1,2) are odd polynomial fields times e^(-r²), all coefficients rational. For this weight the derivative operator is ∂_i−2x_i. Define V_j=<Lu_*,K_j(u_*)>/(2π/3)^(3/2). Exact rational integrals give V_1=64/27, V_2=544/27.

Use the unitary Fourier convention. For an odd real polynomial h times e^(-r²), its transform is i·2^(-3/2)e^(-|k|²/4) times a real Hermite polynomial h_F. Obtain h_F by replacing each monomial x^e with (-1)^((|e|−1)/2)∏_i (∂_i−k_i/2)^e_i applied to 1. Let c_F and k_{j,F} be the resulting real polynomials for C(u_*), K_j(u_*), respectively. (Here c_F is a polynomial name, not the unitary Fourier constant.) Full Leray inner product is exactly

    <𝓟 C(u_*),K_j(u_*)> =
      (2π)^(3/2)/8 · J_j,
    J_j = E[c_F·k_{j,F} − (k·c_F)(k·k_{j,F})/|k|²],   k∼N(0,I).

All terms explicit. The pressure part is the longitudinal projection subtraction, never dropped. For even monomial with total degree 2n,
    E[k^(2a)/|k|²]=∏_i (2a_i−1)!!/(2n+1)
by radial/angular independence and ratio E[r^(2n−2)]/E[r^(2n)]=1/(2n+1) for the radial χ_3 law (also valid n=0). Odd component exponents give zero. This removes singular radial denominator with exact Gaussian moments, not approximate Poisson solve.

Independent exact results:
    j=1: raw Fourier E=−511/256,
         longitudinal pressure subtraction coefficient =−12917929/7687680,
         J_1=−2427401/7687680.
    j=2: raw Fourier E=−138815/4096,
         longitudinal pressure subtraction coefficient =−307514981/12300288,
         J_2=−3417077/384384.

Checks include direct local physical-space unprojected integrals = Fourier raw (Plancherel, with (2π)^(3/2)/8=(π/2)^(3/2)), projected pairing symmetry and nonnegative self-pair, derivative Euler homogeneity <u_*,K_j>=3G_j(u_*), independent direct cubic derivative in direction Lu_* equals V_j and 125 exact radial identity tests. Thus sign/normalization not inferred from floating samples.

Restore β,ν using s above. Exact normalized true derivative:
    G_j′/(ν²β²π^(3/2)) = −s V_j − (27/32)√2 s² J_j.
Reason: quadratic source and quadratic test scale as β⁴, Fourier integration gives factor 2^(3/2)/8=√2/4 after dividing π^(3/2); β²/ν²=(27/8)s². Viscous term scales νβ³(2π/3)^(3/2); normalized coefficient s.

At calibrated s=2817/8:
    P′/(ν²β²π^(3/2)) = −2504/3 + (173363525406801/5248122880)√2,
    G_A′/(ν²β²π^(3/2)) = −21284/3 + (244045592510877/262406144)√2.
Both are actual full NS derivatives at initial field; pressure longitudinal parts explicitly included. Inserting into exact D_new′ formula gives

    **D_new′/ν² = 8560683520/12022767 + (9016374203717247/330572103680)√2 > 0**

exactly. For arbitrary s>0 the full pressure expression simplifies to

    D_new′/ν² =
    −1453530984/30724849
    + (1270530880/829570923)s
    + [39750656/22398414921 + (1136209023/5165189120)√2]s².

All nonconstant coefficients strictly positive; constant plus linear term already positive at s=6507/32. Hence D_new′>0 throughout the actual initially growing enstrophy parameter range s>6507/32, in particular whenever both growth and D_new<0 hold. This is a genuine exact adverse curvature for this witness: D_new(0)<0 but D_new′(0)>0 at calibrated s. Smoothness implies these strict initial signs persist on some short genuine history interval, but neither a later crossing nor indefinite monotonicity follows.

## 3. Separate first-Fourier-jet compatibility and proof boundaries

In unitary convention the first jet D_k û0(0) has entries 23=−iβ and 32=+iβ, all others zero: from standard Gaussian moments ∫x_j f_i g=(2π)^(3/2) times those real skew coefficients before −iβ. Hence this actual initial datum has nonzero skew angular impulse and falls into the explicit data-restricted positive-energy-floor theorem c966ff97…. The assigned dilation changes this skew first jet by q^(-3), incompatible with the conservative skew low-output angular component of true Duhamel law (nonlinear leading stress symmetric). This is another exact incompatibility of the assigned path; energy floor does not exclude singularity with positive energy. No inference to arbitrary A0=0 initial data.

Reproducibility: script verify_gaussian_full_pressure_Dprime.js (a7404638a2684ab5c1186279bc8f8aca9ee5a5cf) uses exact BigInt rationals for polynomial differentiation, local/ Fourier Gaussian moments, radial inverse and final √2 polynomial. 479 exact assertions passed in independent run; finite arithmetic rechecks complement analytic formulas, not proof of global trajectory. No simulation, no omitted pressure field, no arbitrary projection. All β powers and ν factors explicit.

DOKAZANO: exact actual initial Gaussian moment law and higher mismatch, exact full pressure-containing D_new′ with stated sign and amplitude thresholds. OTVORENO: uniform cumulative upper primitive for actual common GA/A net on all still unpaid owners, arbitrary repeated/continuous adverse phases, and all admissible fixed data. No imposed future feedback sign. Original physical ¾D3 and full J_E/A unchanged.
