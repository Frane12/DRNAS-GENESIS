# NEMESIS — Gaussian covariance-constrained stress upper bound
17 Dec 2026 local. Prewrite HEAD 471a930f2d40733beaf40b962754d304de8008d0. Additive to 471a930f, distinct from P0 spectral overlap. No bibliographic novelty claim. Kinematic estimate for divergence-free Gaussian-filtered fields and conditional application to DSS profile.

Fix sigma>0, U=H_sigma W, T=H_sigma(W tensor W)-U tensor U, k=tr T/2 and G=grad U (G_ij=partial_j U_i). Gaussian displacement Z has covariance 2sigma I. The cross covariance E[(W(y+Z)-U) tensor Z]=2sigma G by Gaussian integration by parts. Its block covariance is PSD, so by Schur complement 2sigma G G^T <= T. Also tr G=0. This needs only Gaussian-integrable W and differentiation; the DSS decay assumptions of 471a930f suffice.

Diagonalize T, eigenvalues lambda1>=lambda2>=lambda3>=0. In that orthonormal basis |G_ii|<=sqrt(lambda_i/(2sigma)) and sum G_ii=0. For every real c,
    |S:T| <= (2sigma)^(-1/2) sum_i sqrt(lambda_i)|lambda_i-c|.
This bound minimized in c is the exact algebraic supremum subject to the stated matrix constraint and trace zero: choose diagonal G; the resulting box-constrained linear program with sum zero has the displayed dual optimum (weighted median). No claim that every extremizer is realized by a decaying solenoidal field. With k>0 set p_i=lambda_i/(2k), p1>=p2>=p3>=0, sum p_i=1, and m(p)=min_c sum sqrt(p_i)|p_i-c|. Then
    |S:T| <= (2/sqrt(sigma)) k^(3/2) m(p).
m=0 both at isotropic p=(1/3,1/3,1/3) and at rank one p=(1,0,0). Set contribution zero when k=0. Thus anisotropy alone need not drive transfer; the rank-one limit also suppresses it at the same Gaussian width.

Choose c=p1. For fixed p1, f(x)=(p1-x)sqrt(x) is concave on x>=0 (f''=-p1/(4x^(3/2))-3/(4sqrt(x))<0). Jensen gives
    m(p) <= (3p1-1)sqrt((1-p1)/2) <= 4/9.
The squared difference from (4/9)^2 is exactly (p1-7/9)^2(9p1-1)/2>=0 on p1 in [1/3,1]. Equality in the algebraic optimization at p=(7/9,1/9,1/9): weighted median p1 and diagonal G proportional to (-2,1,1)/3 in normalized covariance units, which obeys GG^T<=diag(p). Therefore the best coefficient for the relaxed matrix optimization is
    |S:T| <= 8/(9 sqrt(sigma)) k^(3/2).
Compare Frobenius-only coefficient sqrt(8/3)/sqrt(sigma); this improves it by about 45.6%. Independently executed JS sampling of the simplex at denominator 300, 45451 points, zero violations, sampled max m=.4444277219 at (.78,.11,.11). Exact BigInt polynomial identity checked on rational p1 with denominators 1..300, zero failures. These are algebra checks, not DNS.

Integrate the signed production Pi=-int S:T; Q=int k, V=Q²/int k². By Cauchy, int k^(3/2)<=Q sqrt(Q/V), hence
    Pi/Q <= 2/sqrt(sigma) * int k^(3/2)m(p)/Q <= 8/(9sqrt(sigma))*sqrt(Q/V).
Retain signed Pi on the left. No extra physical dissipation or additive budgets. For a hypothetical nonzero rotated DSS profile with sufficient decay and regularity, prior 471a930f gives the exact cycle identity
    mean Pi/Q = mean [nu Y-(nu-sigma)Y_sigma]/Q -1/2 >1/2, 0<sigma<=nu.
Combining,
    mean [int k^(3/2)m(p)/Q] > sqrt(sigma)/4,
    mean sqrt(Q/V) > 9 sqrt(sigma)/16.
At critical sigma=nu the sharper actual RHS for the last bound is (9sqrt(nu)/8)(mean nu Y/Q -1/2). No assumptions of monotone Q,V. Dimension check: similarity W has units length/sqrt(time), sigma and nu length²/time; k and Q/V have W² units; Pi/Q dimensionless in similarity time. In physical coordinates sigma_phys=tau sigma and sqrt(Q_phys/V_phys)=tau^-1/2 sqrt(Q/V), so the coefficient has the physical inverse-time dimension.

A certified mean sqrt(Q/V)<=9sqrt(nu)/16 at sigma=nu would refute a nonzero DSS profile. The shape-resolved test can refute even when that scalar bound fails, if its certified upper mean is <=sqrt(nu)/4. No such estimate established for AB: there is no universal upper bound on covariance amplitude from kinematic symmetry alone (amplitude scaling), and actual profile data are missing. The two tests are nested, not independent budgets. Pressure is absent from integrated Q but changes the evolving covariance and cannot be assigned a universal sign. The result is a necessary condition on DSS, not global regularity, and not a refutation of AB.

Operational: actual main read, recent Actions IDs unchanged relative to previous cycle, latest lemma run 49915322266. No new archive or profile data, new DNS, grid/dt or interval certification, or dispatch. Next priority: independently obtain or bound the actual phase-resolved joint eigenvalue/energy distribution for AB; avoid further purely kinematic bounds if no new profile information. Global R3 open.
