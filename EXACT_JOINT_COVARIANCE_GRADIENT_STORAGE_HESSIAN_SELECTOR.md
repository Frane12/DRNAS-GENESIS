# Exact signed gradient–covariance storage joint Hessian response

**DOKAZANO:** exact combined identity and a genuine pointwise favorable sector for its entire coupled viscous block, including all mixed derivatives and preserved nonnegative shares. **OTVORENO:** other physical sources, endpoints and transfer into original alpha/I_b cumulative closure. No new J_E/A, ¾D3.

## Full NS conventions and exact new joint identity

On a smooth fixed nonzero unforced NS history, U=||u||²₂,Z=||ω||²₂,A=||∇ω||²₂, q=Sω, P=∫ω·q, Y=P−νA,k=Y/Z=Z′/(2Z), p=P/Z,m=A/Z. Use
[
  ρ=|ω|²/Z,quad j=ω·q/Z,quad d=|
ablaω|²/Z,quad
  h=j-kρ,quad g=h-
u d,quad r=ρ+epsilon,quad v=log r,quad
  b=log(1+ρ/epsilon),quad B=intρb,quad W=b-B.
]
Fixed ε>0; ∫ρ=1. Let C=∫bg (∫g=0), I=∫r|∇v|², J=C+νI/2. All integrations over full domain; material advection integrates out by incompressibility and appropriate decay or periodicity. Use ℒ=D_t−νΔ. F=∇p_pressure⊗ω+2νΣ_l ∂_l u⊗∂_lω, so ℒq=−div F. In the archived prior covariance/Fisher identity,
[
 J'=int Wmathcal T-4kC+2int g²/r-
uint r
abla v·S
abla v-
u²int r|
abla²v|²,
]
[
 mathcal T=(|q|²-4ν
ablaω:
abla q+
 2ν
ablaω:(
ablaω A_{m mat})+2ν²|
abla²ω|²-omega·mathrm{div}F)/Z .
]
Here A_mat=∇u, conventions ℒ∇ω=∇q−∇ω A_mat, no pressure projection discarded.

The exact normalized gradient equation:
[
 mathcal L d=T_d-2kd,quad
 T_d=2/Z(
ablaω:
abla q-
ablaω:(
ablaω A_{m mat})-
u|
abla²ω|²),
 quad mathcal L b=2g/r+
u|
abla v|².
]
By full product rule,
[
 (int b d)'=int bT_d-2kint bd+2int dg/r+
uint d|
abla v|²-2
uint
abla v·
abla d.
]
This is the actual uncentered gradient storage, not “C_d” alone. With K=J+2ν∫bd and β=b+B:
[
egin{split}
 K'={}& Z^{-1}int W (|q|²-omega·mathrm{div}F)
   +4
u B Z^{-1}int
ablaomega:
abla q\
 &-2
u Z^{-1}inteta,
ablaomega:(
ablaomega A_{m mat})
   -4kint b h-
uint r 
abla v·S
abla v
   +2int h²/r\
 &+
u²intmathcal V,\
 mathcal V={}&-2eta|
abla²(omega/sqrt Z)|²-r|
abla²v|²
     -4
abla v·
abla d+2d|
abla v|²-2d²/r .
end{split}
]
All signs follow directly from 2g²/r+4νdg/r=2(h²−ν²d²)/r, −4νW+4νb=4νB and +2ν²W−4ν²b=−2ν²β. The deformation terms combine as +2νW−4νb=−2νβ. Norm/transport term −4k(C+ν∫bd)=−4k∫bh retained; not automatically dissipative. In particular the previously troublesome centered higher viscous source becomes nonpositive for all β≥0, but its coupled mixed gradient terms remain. Comparison with prior centered C_d=∫b(d−mρ): K=J+2ν C_d+2ν mB. This is **different** from earlier J+ν C_d pure high-source cancellation; they cannot be claimed as two spendable controls of the same term.

## Exact coupled tensor completion and actual favorable selector

At a fixed time define w=ω/√Z, H_ij=∂ij w, d=Σ_j|∂_j w|². Let
[
 L_{ij}=	frac12(v_ipartial_j w+v_jpartial_i w),quad
 C_{ij}^{m mat}=2partial_i w·partial_j w/r-v_i v_j,quad
 (
abla²v)_{ij}=C_{ij}^{m mat}+2w·H_{ij}/r .
]
By Hessian symmetry −4∇v·∇d=−8ΣH_ij·L_ij exactly. For reserves 0≤τ,σ<1 define m0=2(1−τ)β and
[
 mathsf M=m0 I+4(1-sigma)ww^	op/r,quad
 f_{ij}=4L_{ij}+2(1-sigma)C_{ij}^{m mat} w.
]
For nonzero fluid Z>0, B=∫ρ log(1+ρ/ε)>0 hence β>0; no uniform lower bound asserted. Full completion:
[
egin{split}
 mathcal V={}&-2τβ|H|²-sigma r|
abla²v|²\
 &-sum_{ij}(H_{ij}+mathsf M^{-1}f_{ij})·mathsf M(H_{ij}+mathsf M^{-1}f_{ij})\
 &+sum_{ij}f_{ij}·mathsf M^{-1}f_{ij}-(1-sigma)r|C^{m mat}|²
     +2d|
abla v|²-2d²/r.
end{split}
]
This is one joint vector completion, not separate Young bounds on the dependent H and Hess v. Rank-one inverse without direction normalization:
[
 mathsf M^{-1}=m0^{-1}I-rac{4(1-sigma)ww^	op}{r,m0(m0+4(1-sigma)ρ/r)}.
]
Hence a genuine zero-defect sector is the pointwise selector
[
 sum f·mathsf M^{-1}f le (1-sigma)r|C^{m mat}|²+2d²/r-2d|
abla v|².
]
It may be written multiplying positive m0(m0+4(1−σ)ρ/r) to avoid singular denominators in the condition. At such points the entire viscous block is ≤−2τβ|H|²−σr|Hess v|² and the additional square; all those reserved fractions remain part of **this** K identity, not new independent dissipation.

A simpler orientation-dominated sub-sector can be shown without using any Fisher Hess square (σ=1 permissible as separate limiting formula). Since |L|²≤d|∇v|², exact completion yields cost ≤8 d|∇v|²/[(1−τ)β]. Thus sufficient
[
 [2+8/((1-	au)eta)]r|
abla v|² le 2d.
]
For β≥1,τ=1/2, sufficient r|∇v|²≤d/9. Where d,ρ>0, ratio s=r|∇v|²/d=4ρ/r·d_rad/d; hence truly small amplitude-gradient relative orientation gradient. At d=0 use undivided inequality. No denominator involving orientation direction at zeros.

The full selector can strictly improve this sub-sector algebraically. At rank-one scalar gradient with s=1 and ρ/r=1/4 (thus d_rad=d), normalized r|Cmat|²/(d²/r)=1. With τ=σ=1/2, m0=β, f longitudinal and |f|²/(d²/r)=81/4, M longitudinal eigenvalue β+1/2. Remaining normalized residual = (81/4)/(β+1/2)−1/2, nonpositive for β≥40; crude sector fails s=1 at any finite β. This establishes possible larger paid pointwise geometry, not sustained dynamic realization or global closure.

## Exact global pointwise obstruction and remaining source

Even H=0 can make ℒ's viscous block positive. With d>0 set Kmat=(∇wᵀ∇w)/d PSD trace1, s=r|∇v|²/d and e the direction of ∇v when nonzero. Then for H=0,
[
 mathcal V=(d²/r)[2s-2-|2Kmat-s ee^	op|_F²].
]
Rank-one scalar Kmat=eeᵀ, s=3 (ρ/r=3/4) makes bracket=3, irrespective of how large β is. Such scalar local jets obey the relation between amplitude and gradient, but no claim of a divergent NS history follows. Thus no universal pointwise sign from merely adding the new β-weighted higher Hess term. In particular global high density alone is insufficient. Complement remains signed.

Endpoints also matter. New K satisfies
[
 K=
u m B+
uint bd+
u I/2+int W(j-pρ),
]
since h=j−pρ+νmρ. It is ≥J by added nonnegative storage, not necessarily nonnegative itself. Exact covariance bound
[
 |int W(j-pρ)|≤sqrt{V_S/Z}sqrt{mathrm{Var}_{ρ}(b)},quad
 V_S=|q-pω|_2² .
]
On Y>0 the existing enstrophy inequality gives A≤Cν^-4 Z³ and positive data-dependent low Z floor; Hölder+Sobolev ||q||₂≤C Z^(1/4)A^(3/4), so √(V_S/Z)≤C Z². Also ∫ρ b²≤C(1+log Z)² by splitting at ρ∼Z³ or using moment tail (∫ρ²≤C Z³). Thus K_-≤C Z²(1+log Z) there, which may help previously used weakened record normalization, not an unweighted endpoint bound.

The positive source 2∫h²/r≤2||q-kω||₂²/Z=2V_S/Z+2ν²m² uses orthogonality but remains an unclosed actual source at critical weight. So do pressure and deformation/stretching terms and arbitrary history/centered motion. The selector only controls its own coupled viscosity block on indicated geometry and may be integrated pointwise there without additional cost. No implication of full alpha/I_b closure, no assumed monotone sign, and no new original J_E/A or ¾D3.

