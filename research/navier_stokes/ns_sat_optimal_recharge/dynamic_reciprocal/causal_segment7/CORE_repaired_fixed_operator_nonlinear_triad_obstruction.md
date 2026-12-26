# CORE repaired fixed-operator compatibility and genuinely nonlinear triad obstruction

Independent adversarial continuation of abstract model 56e78549. No global proof/counterexample, no dissipation debit.

## 1. Fourth spectral node repairs the B' instantaneous test

Keep exact scalar data of the prior model ν=1, H=1/4096, κ=1/32768, v=1/4, p0=17/65536, g0=23/65536, Z≥1, U=65536(1+1/Z), A=HZ³, B=(1+v)H²Z⁵, Z'=κZ³, P=p0Z³, GA=A g0 Z², m=A/Z, γ=(Z/U)/m. In enstrophy-weighted representation use nodes (x,1,2,3) with t=w3=1/128 and
 x=(v−2t)/(2(1/γ−1−t/3)), w0=(v−2t)/((1−x)(2−x)),
 w2=(v−2t)/(2−x)−2t, w1=1−w0−w2−t.
 Then weights strictly positive, sum 1, E[x]=1, E[x²]=1+v, E[1/x]=1/γ exactly. The third normalized moment C3=1+3v+6t+(v−2t)x. Freeze L eigenvalues λ_i=m x_i at the instance, |u_i|²=Z w_i/λ_i, N_i=Z² q_i u_i.

Let y_i=w_i q_i/x_i. Require Σy=0, Σx_i y_i=p0, Σx_i² y_i=g0, Σx_i³ y_i=H C3+5(1+v)κ/2 = H(35/16+15x/64). Exact Vandermonde inverse yields
 y_i/H=[35/16+15x/64−e1(other nodes)23/16+e2(other nodes)17/16]/∏_{j≠i}(x_i−x_j).
 Explicit numerators over their respective denominators:
 i=0: 21/4+15x/64;
 i=1: 11/8+263x/64;
 i=2: −3/8+195x/64;
 i=3: 127x/64.
 Thus ⟨N,u⟩=0, P and GA match original, and GB=H²Z⁷Σx²wq, C4=H³Z⁷ C3. B'=2GB−2C4=5(1+v)H²κZ⁷ exactly. Original three-node incompatibility is repaired by one extra degree of freedom.

Uniform elementary bounds: 0<x<1/248; w0≥15/128,w2≥13/128,w1≥3/4,w3=1/128; |y0|≤H,|y1|≤H,|y2|≤H/4,|y3|≤H/100. Then
 Σw q²/x = Σx y²/w <5H²; Σw q²=Σx² y²/w <5H²,
 both strictly below 1/262144=64H². All original norm caps and tensor P,GA caps unchanged; actual joint Hilbert Bessel bounds hold automatically. This passes U',Z',A',B' at *each frozen operator instance*. Four moving spectral atoms cannot by themselves be a single continuous fixed-L discrete history. Full NS nonlinear realization not established.

## 2. First low-frequency obstruction independent of parity

For any real Schwartz solenoidal profile u*, consider assigned backward-rescaling trajectory u(x,s)=β Q(s)u*(Q(s)x), Q'=κQ³, κ=2ν Z*/U*, with assigned F=u_s+νLu. This satisfies energy orthogonality and every fixed-operator moment derivative by construction; choosing β large makes scalar NS norm/tensor upper bounds hold since F linear in β whereas their RHS for norm is quadratic in β and cubic source is β³ vs assigned β².

If actual full NS holds, Fourier profile equation at Q=1 requires
 κ(−2−ξ·∇_ξ)û*+ν|ξ|²û*=−iβ P_ξ ξ_j widehat(u*_j u*)(ξ),
 Fourier normalization common (harmless convolution constants).
 Smooth divfree û*(0)=0, its first Taylor matrix A has ξ·Aξ=0 hence A^T=−A and is pure imaginary by reality. Define symmetric real T=widehat(u*⊗u*)(0), proportional to integrated velocity covariance. At ξ=s n, |n|=1, divide by s and let s↓0:
 −3κ A n=−iβ P_n T n.
 Multiply by conjugate A n and integrate sphere; P_n drops since n·A n=0, ∫(A n)^*·T n proportional to tr(A* T)=0 by skew-symmetry. Hence A=0. Then P_n T n=0 for all n, so T is scalar multiple identity. No parity assumption: any anisotropic stress or nonzero first velocity Fourier jet is impossible for this assigned selfsimilar profile to be actual NS.

Similarly if A=0,T isotropic, the second-order projected stress polynomial C_i(ξ)=Σ T_{ijk} ξ_j ξ_k with T_{ijk}=widehat spatial first moment of u_i u_j (constant phase factors harmless) must have ξ·C(ξ) divisible by |ξ|² for smoothness. Indeed the only rational projection term is ξ(ξ·C)/|ξ|², homogeneous of degree 2; smooth at origin only if polynomial, equivalently |ξ|² divides ξ·C since gcd(|ξ|²,ξ_i)=1. This is a genuine nonlinear angular/pressure constraint absent scalar moments.

## 3. Deliberately pass parity and first low-frequency test; fail actual trijad

Fix k_j=e_j (j=1,2,3), polarizations a_1=e2,a_2=e3,a_3=e1. Let χ smooth nonnegative radial bump supported ball radius ε, positive near origin. Put at positive k_j the real polarization χ(ξ−k_j) P_ξ a_j times constant phase exp(i θ_j), and conjugate reflected negative packet; all six supports disjoint. Choose θ_1 not 0 or π to break evenness. This is a real Schwartz exactly divergence-free R³ profile (Fourier compact away zero), A=0. Its stress T is exactly isotropic: each pair contributes diagonal matrix by reflection symmetry of transverse coordinates, and cyclic rotations of the three identically shaped packets sum equal diagonals. Phases do not affect stress due disjoint supports. Thus parity and first projected low-frequency tests are deliberately repaired.

At ξ*=e1+e2 (outside all six packets), only the positive e1/e2 input pair and swapped order can contribute for sufficiently small ε; every other lattice pair sum stays separated. Removing their common phase exp(i(θ1+θ2)), the symmetrized convective integral projected onto e3 converges uniformly in packet coordinate to
 e3·P_{ξ*}[(e2·e2)e3+(e3·e1)e2]=1.
 More concretely choose ε small so this real integrand >1/2 for all p in the overlap; χ(p−e1)χ(ξ*−p−e2)=χ(p−e1)^2 positive integral. Hence actual projected nonlinearity N_NS(ξ*)≠0 with exact sign of phase-removed e3 component (overall −i convention). Assigned rescaling F at Q=1 has Fourier support contained in original six packet supports, including derivatives with respect to Q; thus F(ξ*)=0. At any Q the same mismatch occurs at Q ξ*. This is explicit trijad proliferation obstruction after both parity and linear low-frequency fixes, not a scalar moment violation.

The assigned trajectory has U=β²Q^-1 U*, Z=β²Q Z*, A=β²Q³ A*, B=β²Q⁵ B*, and all fixed L moment ODEs exactly with assigned F; true P/GA size estimates, tensor and actual Hilbert projection caps can be tested as algebraic caps on F and satisfied for β sufficiently large (constants fixed, scaling as above; all relevant integrals finite). At finite horizon Q→∞, all known scalar ∫Z,a finite, weighted sources finite, while n−νJ_E/A=κQ² and ∫Q²dt diverges logarithmically. These are kinematic statements with assigned F, not full NS.

Optionally add disjoint low-frequency pure heat packet supported in |ξ|<(1−ε)Q0/4 (F_low=0). Energy limit then strictly positive, high moments retain asymptotics, all fixed L identities and previous caps persist for β large, initial Q0 large. Low-high and low-low nonlinear sums cannot reach Q(e1+e2) (separation ≥Q from each original high center), so same genuinely nonlinear obstruction. This also avoids the artificial moving-low-mass failure of strong L² Cauchy. No claim any actual NS trajectory follows this assigned path, no proof all other nonlinear profiles impossible.

Conclusion: repairing B' with another node and even repairing all fixed-operator moment equations along continuous rescaling does not establish actual nonlinear realizability. Explicit phase/polarization/triad information is essential, and low-frequency constraints survive even after parity is removed. No global conclusion, no extra viscosity or D3 debit.
