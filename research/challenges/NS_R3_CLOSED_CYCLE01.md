# NS R3 CLOSED-CYCLE01 — signed chain interruption and logarithmic occupation

Research-only successor to HY-TAIL05 #207, exact parent d38c7076acdb3ffbb5f0dcd47248cffc96ccda7c. Dedicated run 47214001865 and common regression 47214001817 succeeded. Six parent JSON records are individually SHA-256 pinned. This integrates the signed high-strain determinant decomposition, viscosity allocation, energy clock, harmonic shell exchange and lifecycle occupation. No changes to main, scheduler, solver, registry or theorem memory.

## Analytic reduction on R3 (independent review required)

For an existing smooth solenoidal finite-energy unforced R3 solution, E=||u||2^2/2, Z=||omega||2^2/2, Q=||grad omega||2^2/2, S=sym grad u. E'=-2 nu Z, Z'=P-2 nu Q, P=-4 int det(S). Choose fixed k0>0 and k_j=2^j k0. S_j=P_{|xi|>k_j} S, H_j=||S_j||2^2, Q_j=||grad S_j||2^2, P_j=-4 int det(S_j), G_j=P_j-2 nu Q_j. P_j is the self-production of the high-pass velocity, NOT the actual derivative of H_j. The cross-scale contribution to the latter is separate. All high complements are entire R3 tails.

Let m(t) be the least j with G_j<=0. This exists on every smooth prefix: the inherited HY bound |P_j|<=c (H_j Q_j)^(3/4), c=1/(4 sqrt(2 pi))<1/10, and Q_j>=k_j^2 H_j imply G_j<=0 whenever H_j<=400 nu^2 k_j. Since H_j<=Z, sufficiently high j works at any existing smooth time. Thus m is measurable and bounded on compact smooth subprefixes. This does NOT give a uniform bound approaching a candidate singularity.

For j<m all G_j>0. Define active sets I_j={m>j}={G_i>0 for all 0<=i<=j}. A single nonpositive full-tail self-production gap interrupts this chain; no assertion that every finer tail is simultaneously nonpositive is needed. I_j is a subset of {H_j>400 nu^2 k_j}; these sets are nested. Positive-part telescoping gives the exact pointwise identity
    (G_0)_+ = sum_{j<m} [(G_j)_+-(G_{j+1})_+].
Let h_j=H_j-H_{j+1}, A_j=S_j-S_{j+1}, q_j=Q_j-Q_{j+1}>=0. For the trace-free symmetric strain, differentiation of det(B+theta A_j)=tr((B+theta A_j)^3)/3 and orthogonality give
    |P_j-P_{j+1}| <= (4/sqrt(6)) ||A_j||inf (H_j+2 H_{j+1})/3.
Fourier shell Cauchy-Schwarz gives ||A_j||inf <= sqrt(7)/(sqrt(6) pi) k_j^(3/2) sqrt(h_j).
Write C=2 sqrt(7)/(3 pi), J_j=[(G_j)_+-(G_{j+1})_+]_+. Since q_j>=0,
    0<=J_j<= [G_j-G_{j+1}]_+ <= |P_j-P_{j+1}| <= C k_j^(3/2) sqrt(h_j) H_j.
Define eta_j=J_j/(C k_j^(3/2) sqrt(h_j) H_j) when denominator>0, else 0. Thus 0<=eta_j<=1. This captures the actual signed shell interaction and shell viscosity (not a universal bound on its time evolution). Define b_j(t)=2 nu int_{I_j cap [0,t]} H_j ds, d_j(t)=2 nu int_{I_j cap [0,t]} eta_j^2 h_j ds, tau_j=measure(I_j cap [0,t]). Then d_j<=b_j and tau_j<=b_j/(800 nu^3 k_j). These use the actual signed chain, not every amplitude exceedance.

Put Z*=nu^4/E0, L=1+log(1+Z/Z*), Phi=log L (zero datum handled separately), ell_j=1+log(1+400 nu^2 k_j/Z*). On I_j, L>=ell_j. The exact decomposition
    Z'=P-P_0-2 nu (Q-Q_0)+G_0
and the mixed bound |P-P_0| <= (4/sqrt(6))||S_{<=k0}||inf Z imply
    Phi(Z(t))-Phi(Z(0))
    <= (2 k0^(3/2)/(3 pi)) sqrt(t E0/(2 nu))
       + sqrt(7)/(60 pi nu^2) sum_j k_j sqrt(b_j(t)d_j(t))/ell_j.
For the shell contribution divide by (Z+Z*)L, use H_j/(Z+Z*)<=1, then Cauchy-Schwarz in time:
    int_{I_j} eta_j sqrt(h_j) <= sqrt(tau_j d_j/(2 nu))
        <= sqrt(b_j d_j/(1600 nu^4 k_j)).
For the low contribution use ||S_{<=k0}||inf<=k0^(3/2)sqrt(Z)/(sqrt(6) pi) and int Z<=E0/(2 nu). Each compact smooth prefix has finitely many active shells. A uniform finite bound of the weighted series over all t<T* at any finite candidate first singular time gives bounded Phi and hence H1 continuation, contradiction. A simpler sufficient upper replaces d_j by b_j; retaining eta and the signed-chain occupation is no stronger than the previous amplitude-only requirement. One may also retain signed differences before integrating rather than taking their positive parts. A uniformly bounded m(t) on each finite smooth prefix approaching T* is another sufficient condition. No such arbitrary-data uniform bound is established.

## Obstructions, not NS singular solutions
The Gaussian curl family from DRNAS_R3_teorem_regularnosti.pdf has the moments listed in the code at amplitude 1. Fixed-energy concentration u_b(x)=b^(3/2)u(b x) gives E unchanged, Z~b^2, Q~b^4, P~b^(9/2). At nu=1, b=(100*2^n)^2 ensures for every k=2^j<=2^n,
    G_j >= b^4(16 sqrt(b)-2525/2) - (247/6) k^3 b^2 > 0.
Use pi in (3,22/7), E<9 and the mixed low-energy bound. Thus no universal fixed cutoff depending only on E0 and nu can work over arbitrary initial data. This does not refute datum-dependent or temporal bounds.

An artificial scalar trajectory at nu=1 has Z'=a Z^3, Q=a Z^3, P=3Q, a=1/80^4, Z0=6400, E=1+2/(a Z). It obeys both scalar balances, E Q>=Z^2 and the HY production bound (P/(ZQ)^(3/4)=3/80<c), and blows up at time 1/2 with finite energy expense 12800. Assigning all enstrophy abstractly to the shell containing k_eff=Z/6400 is only scalar bookkeeping, NOT a realizable velocity or PDE spectrum; in that model all earlier gaps are positive and b_j=12800/2^j, d_j>=1/2^j (eta_j>=1/80). The weighted cost then diverges harmonically. This shows why an independent PDE dynamical constraint is needed rather than just algebraic bounds. No counterexample to Navier-Stokes.

## Archive experiment
Pinned parent six artifacts (run 47214001865), 870 snapshots, all resolved original cutoffs retained. Verify endpoint signed tail energy and enstrophy stage balances from the saved data. Robust numerical negative sign uses D_j>1e-10 max(1,D_total) and G_j<=-1e-7 D_j; near-zero tails are not accepted as sign evidence. Record first robust signed stop and first conservative amplitude proxy separately, all unresolved cases, and simultaneous positive energy transfer despite negative self-production. Interpolated active budgets and trapezoidal clock integrals are diagnostics only. A periodic finite-grid cutoff is not an R3 full-tail certificate. No continuum inference between samples, no new native decision or global proof. Universal regularity remains UNKNOWN.
