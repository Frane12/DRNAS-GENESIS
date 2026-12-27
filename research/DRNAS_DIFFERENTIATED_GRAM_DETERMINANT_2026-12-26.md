# DRNAS — differentiated common Gram determinant
26 Dec 2026. **Exact signed dynamic identity; no claimed sign or closure.** Supplement to 4a97a0b... and independent CORE audit 5a4d483... . Use smooth full projected unforced NS, L=−Δ, N(u)=−𝓟(u·∇u), u_t=N−νLu. All higher differentiated moments require smooth prefixes, not assumed uniform at T*. U=2E, Z,A,B as before, C4=||L²u||², P=<N,Lu>, G_A=<N,L²u>, G_B=<N,L³u>. Rows
  M0=(U,Z,A), M1=(Z,A,B), M2=(A,B,C4),
  N0=(0,P,G_A), N1=(P,G_A,G_B).
Original laws M0′=2N0−2νM1, M1′=2N1−2νM2. Exact Γ=2 det(M0,M1,N0)=2G S_o.
 
## 1. New whole-row cancellation in the first time derivative
Differentiation of the determinant gives
 Γ′/2=det(M0′,M1,N0)+det(M0,M1′,N0)+det(M0,M1,N0′).
The **entire first term is identically zero**, not just its viscous part, because M0′ is a linear combination of the other TWO rows. Thus
 Γ′/2=2det(M0,N1,N0)−2νdet(M0,M2,N0)+det(M0,M1,N0′).
This retains genuine viscous evolution in the second row and nonlinear derivative. Expanded first determinant:
 2det(M0,N1,N0)=2[U G_A²−Z P G_A+A P²−U G_B P].
Expanded second:
 det(M0,M2,N0)=(U C4−A²) (−P)+F G_A.
These match direct product differentiation of G G_A−F P and cancel the spurious repeated first-row derivative before any bounds. In particular signs of remaining quadratic interactions are unconstrained: the term involving G_B P persists. This is not a new scalar monotonicity mechanism.

## 2. Full pressure projection and viscosity of nonlinear derivative
Let DN_u[h]=−𝓟(h·∇u+u·∇h). Then N_t=DN_u[N]−νDN_u[Lu], exact nonlinear tangent with full pressure projection. No closure obtained by freezing phases or gradients. Define
 p_n=<DN_u[N],Lu>+||∇N||²,
 g_n=<DN_u[N],L²u>+||LN||²,
 p_v=<DN_u[Lu],Lu>+G_A,
 g_v=<DN_u[Lu],L²u>+G_B.
Then P′=p_n−νp_v, G_A′=g_n−νg_v, and
 Γ′/2 =
 2det(M0,N1,N0)+det(M0,M1,(0,p_n,g_n))
 −ν[2det(M0,M2,N0)+det(M0,M1,(0,p_v,g_v))].
Every term from actual NS; zero contribution of M0′ has already been removed exactly. Unlike Γ itself, Γ′ generally has genuine viscosity terms. The two positive nonlinear norm terms cannot be considered separate dissipative credits. In a certified local center with interval bound on this whole expression, Γ sign at an anchor can be propagated over a slab by integration without dividing by G, provided all necessary actual higher moment/tangent residuals are certified. H1/H2/H3 alone do not automatically bound C4 or G_B. A future implementation may use equivalent lower-order contractions but must prove the transfer. No artificial sign on Γ′ or Γ.

## 3. Alternative no-division control and structural limitation
Energy cancellation gives P=<N,(L−c)u>, ||(L−c)u||²=G/U. Therefore exact pointwise
 |ell P/A| ≤ ||N|| · [U²B/(Z²+G)−Z]/√(GU).
For positive G and admissible nonnegative F/A, monotone upper obtained by increasing U,B, decreasing Z,G. This reduces one singular factor 1/G to 1/√G from true energy orthogonality; not uniform as G→0. On T³ supply a periodic certified ||N||₂, not unmodified R³ Sobolev constant. On R³ one can use ||N||₂≤C6^(3/2) Z^(.75) A^(.25); no new uniform time-integrability follows. Pair cofactor formulas unchanged.
CORE independent one-form: on positive moment cone x=log m,y=log c,r=V/Δ, the exact source relation reads 2S_o/A dt=ω=dx−r dy, with ω∧dω=−dx∧dr∧dy≠0. No everywhere nonzero C¹ multiplying function of the four current moments makes ω exact on an open moment cone (if d(fω)=0 then f²ω∧dω=0). This obstruction is about arbitrary moment paths, NOT restricted full NS paths; the latter might supply additional correlations. It explains why one cannot simply demand a universal endpoint primitive of the four moments. It does not replace the true needed signed cumulative upper with a new open lemma.

No reserved positive physical reaction charged. Full actual GA/A=ell P/A+S_o/A remains the required source on actual fresh complement of K>1, and original R_rem remains separately open. 
