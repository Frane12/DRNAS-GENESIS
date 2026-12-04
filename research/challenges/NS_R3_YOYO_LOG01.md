# NS R3 YOYO-LOG01 — logarithmic angular coherence and energy-clock closure

Stacked inactive draft on #216, source pin de6a6777b792958ca1ed55dd19ca00708614e4c0. Unforced incompressible NS on R3 with nu>0, smooth finite-energy divergence-free H^s data (s>=7 suffices). Conditional continuation on a maximal smooth prefix; no universal regularity claim. This is a separate geometric route from the Q_j cycle-mean criterion in #216; it does not establish that Q_j bound.

## 1. Hypothesis and conclusion

Write omega=curl u, m=|omega|, xi=omega/m on {m>0}, Y=||omega||2^2, D=||grad m||2^2, U=||u||2^2. Fix R>0 and A<infinity. Suppose throughout the smooth prefix, for all pairs with m(x),m(y)>0 and 0<r=|x-y|<=R,
    |xi(x) cross xi(y)| <= A sqrt(r log(eR/r)).
Then the solution cannot have a finite maximal smooth time. In fact it suffices to impose this on pairs with both magnitudes above any fixed threshold M>0 (see section 4). Constants can depend on the full initial datum, nu, R, M. No automatic bound on A is established. This envelope is weaker at small r than uniform 1/2-Holder angular coherence. Background: H. Beirao da Veiga, Navier-Stokes equations: Some questions related to the direction of the vorticity, DCDS-S 12 (2019), DOI 10.3934/dcdss.2019014; https://www.aimsciences.org/article/doi/10.3934/dcdss.2019014 . The 1/2-Holder sufficient condition is classical (Beirao da Veiga and Berselli, 2002). No novelty or optimality claim about the logarithmic variant in the wider literature.

## 2. Spatial split and logarithmic stretching estimate

The Biot-Savart strain kernel, contracted with xi(x) twice, gives
    |xi(x)^T S(x) xi(x)| <= C int m(y) |xi(x) cross xi(y)| / |x-y|^3 dy.
Here S=sym grad u. The kernel cancellation follows from differentiating the Biot-Savart formula: the directional contraction has a factor xi(x) dot (hat z cross omega(y)), bounded by m(y)|xi(x) cross xi(y)|. The isotropic distributional term does not contribute to the symmetric strain. On smooth prefixes the integral is finite under the angular hypothesis near x and by L2 at infinity. Pressure is not truncated; it is implicit in the full divergence-free dynamics.

The far region r>R contributes at most C R^(-3/2) sqrt(Y) pointwise by Cauchy-Schwarz, hence C R^(-3/2) Y^(3/2) to stretching. For the near region split at ell=min(R,sqrt(Y/D)), assuming Y,D>0; zero cases follow by the finite-energy zero field. Set H=log(eR/ell)>=1. On ell<=r<=R the angular kernel is bounded by A sqrt(H) r^(-5/2). On r<ell, use
    r^(1/4) sqrt(log(eR/r)) <= sqrt(2) ell^(1/4) sqrt(H),
which follows with z=log(ell/r)>=0 from 1+z/H<=2 exp(z/2). The kernel is then bounded by sqrt(2) A ell^(1/4) sqrt(H) r^(-11/4). Use the Hardy-Littlewood-Sobolev inequality I_alpha:L2->L^(6/(3-2 alpha)) and scalar Sobolev interpolation. For alpha=1/2, int m^2 I_alpha m <= C Y D^(1/2); for alpha=1/4, <= C Y^(7/8) D^(5/8). The latter multiplied by ell^(1/4) is <= C Y D^(1/2) by the choice of ell. Thus, with a=C A, the near stretching contribution is at most
    a Y sqrt(D) sqrt(1+log(e+R^2 D/Y)).
The term log(e+R^2 D/Y) is dimensionless. This does not assume the sign of stretching or discard the small distances.

## 3. Absorption and finite energy clock

The enstrophy equation gives Y'/2+nu||grad omega||2^2 = int omega.S omega; ||grad omega||2^2>=D. Put x=D/Y and b=16 a^2 Y/nu^2 for a>0. The elementary bound
    log(e+R^2 x)<=log(e+R^2 b)+x/b
holds by the tangent bound or log(1+t)<=t. Put L_b=1+log(e+R^2 b). After division by Y the near contribution is bounded by
    a sqrt(Y) sqrt(x L_b)+a sqrt(Y) x/sqrt(b)
      <= nu x/2 + a^2 Y L_b/nu.
The first term used Young with nu x/4, the second is nu x/4 exactly. For a=0 the near term vanishes. The remaining far contribution is C R^(-3/2) sqrt(Y) after division. Thus
    Y' <= C Y^2 [1+log(1+Y/Y_*)]+C Y^(3/2)
for any fixed Y_*>0, with finite constants depending on parameters. Set L=1+log(1+Y/Y_*). Then L'<= C (Y+sqrt(Y))L. U'=-2nu Y gives integral_0^T Y<=U(0)/(2nu) and integral_0^T sqrt(Y)<=sqrt(T U(0)/(2nu)). Gronwall bounds L and Y uniformly on any finite prefix. The standard H1 continuation theorem excludes finite maximal smooth time.

For a measurable time-dependent coefficient A(t) the same argument works under the sufficient assumption integral_0^T Y a(t)^2 [1+log(1+a(t)^2/a_*^2)] dt<infinity with fixed a_*>0; constants depend on the reference scales. This is not established by the energy inequality alone.

## 4. High-magnitude-only hypothesis

For threshold M>0 split omega=omega_lo+omega_hi by m<=M versus m>M. The stretching integral on m(x)<=M is bounded in absolute value by M||m||2||S||2<=M Y. For m(x)>M, split S using the linear Biot-Savart strain operator. The low part satisfies ||S_lo||3<=C||omega_lo||3<=C(MY)^(1/3) by Calderon-Zygmund boundedness. Its production is bounded by C M^(1/3) Y^(5/6) sqrt(D), hence <=nu D/2+C M^(2/3) Y^(5/3)/nu. For the remaining high-high part apply exactly the spatial split above; the truncated m is dominated by m in the HLS estimates. The angular hypothesis is only needed on high-high pairs. The two half-dissipation allocations add to nu D. The normalized additional coefficients are C M and C M^(2/3) Y^(2/3)/nu, integrable over finite intervals by the energy clock. Thus continuation also holds under this weaker high-high assumption. No differentiation of the discontinuous truncation is used.

## 5. Exact obstruction to bounding A by energy alone

Use the reversed c=2 Gaussian reference w of #212:
    w=-exp(-|X|^2/2)(x(1-z^2)-2y, y(1-z^2)+2x, z(x^2+y^2-2)).
At points X0=(0,0,0) and X1=(1/2,0,1/2), the polynomial curl factors are (0,0,-4) and (-1/2,13/8,-7/2). Their squared angular sine is exactly 185/969, distance d=1/sqrt(2). The field is Schwartz and divergence-free. Under the fixed-energy concentration u_b(x)=b^(3/2) w(bx), the same angle occurs at distance d/b, with both vorticity magnitudes growing as b^(5/2), so for large b both exceed any fixed M. The reference radius R and physical nu stay fixed. Thus any admissible A_b must satisfy
    A_b^2 >= (185/969) b/[d log(e R b/d)] -> infinity.
A uniform energy/viscosity-only angular bound (even with fixed M,R) is impossible. This is a family of different admissible smooth initial data, not a singular NS trajectory. It does not refute an A bound depending on the entire datum or a time-weighted condition for one solution.

The Osgood boundary is transparent: in normalized energy-clock time, L'<=C L permits no finite-clock divergence; L'<=C L^p for p>1 alone allows scalar blowup (L=(1-s)^(-1/(p-1)) on a finite clock). Such histories are comparison functions, not NS solutions.

## 6. Evidence and limits

Executed local Python/SymPy/Fraction replay: 520 log-envelope, 162 Young absorption, 8 concentration, 96 scalar Osgood fixtures (786 total), plus interpolation and exact solenoidal angular identities. All passed. Local SHA256 7fd89c5b5e27a9a9d3de1a5ccb171dc216157b1973665ca1ddefb9b0a358f019; Git blob 424d1b3b11982d7e36ed903fe038437e948058c0 verified equal. Reproduce python research/challenges/ns_r3_yoyo_log01.py. This checks arithmetic, not the independent continuum premises or trajectory. Independent analytic review PENDING; trajectory NOT_COMPUTED; native_new_decision NOT_RUN; universal_regularity UNKNOWN.

Next: derive a datum-dependent angular envelope or its energy-clock weighted variant on the same solution, especially the high-high near-field pairs. Existing residual and continuum slabs can support a finite-prefix investigation only if they control direction away from zeros and include all spatial tails. Do not equate finite samples with a global angular bound. No scheduler, registry, main or certificate changes. Existing reviewed CORE-gated route required before activation.
