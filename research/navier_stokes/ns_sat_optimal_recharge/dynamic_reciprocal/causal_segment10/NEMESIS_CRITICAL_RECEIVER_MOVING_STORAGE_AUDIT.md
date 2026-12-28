# Critical receiver NEMESIS: complete transfer and moving storage

28 December 2026. **Exact local identities; numerical snapshot audit separate; global regularity open.** Use the definitions in HIGH_RECEIVER_CRITICAL_JOINT_VISCOSITY_EXTREME_TAIL.md on a positive smooth prefix. No fresh J_E/A debit; ¾D₃ untouched. Neither fixed nor moving receiver masks truncate the donor convolution.

Let (λ=|k|², d=λ²/A−5λ/(3Z), N=-Π(u·∇u), mu=Z'/Z, alpha=A'/A). All formulas use actual (N) from full Leray projection. The common net equation is (F=R−2νj=(\log UQ)'=2\int d[\Re(\hat N·\overline{\hat u})−νλ|\hat u|²]dk−2νc).

## Exact complete triad regrouping

For (a+b+r=0), use real-field Fourier symmetry and define
[
\mathcal T_{a;b,r}=-\Re[i(\hat u_a·b)(\hat u_b·\hat u_r)].
]
The full Leray projection drops only in the pairing with its actual solenoidal receiver. By (\hat u_a·a=0), (\mathcal T_{a;r,b}=-\mathcal T_{a;b,r}). Including all ordered triples, a common Fourier convention factor multiplies both sides of
[
 \sum_r D_r \Re(\hat N_r·\overline{\hat u_r})
 =\tfrac12\sum_{a+b+r=0}(D_r-D_b)\mathcal T_{a;b,r}.
]
Thus D=1 gives exact energy cancellation, and D=χd gives the actual complete signed receiver source. This is equivalent to the full spatial trilinear identity ( -\langle u·∇u,D(L)u\rangle=\langle u·∇(D(L)u),u\rangle). It keeps phase information and includes the donor/mediator: no conclusion of dissipative sign for the difference (D_r-D_b). For continuum use integrability from smooth high-Sobolev prefixes or Fourier approximation by solenoidal Schwartz fields; in finite Galerkin all native triples remain exact algebra.

## Dynamic storage, migration, and normalizers

Choose (χ_i(t,λ)\ge0, \sum_{i=l,m,h}χ_i=1). Set
[
 z_i={\intχ_iλ|\hat u|²\over Z},\quad a_i={\intχ_iλ²|\hat u|²\over A},\quad s_i=a_i-5z_i/3.
]
Both z_i and a_i lie in [0,1]. For genuinely smooth moving masks,
[
 s_i'=F_i+M_i-\alpha a_i+5\mu z_i/3,
\quad
 F_i=2\intχ_i d[\Re(\hat N·\overline{\hat u})-νλ|\hat u|²]dk,
\quad M_i=\int(\partial_tχ_i)d|\hat u|²dk.
]
No derivative of ν or donor mask. This is obtained by differentiating each nonnegative normalized share first. Sharp masks in finite mode systems have switching atoms when cutoffs cross a modal shell: the change in s_i includes the signed increment of χ_i multiplied by d|û|² at that crossing. These are not zero, and separate strict crossing times can be nonregular. Smooth masks avoid that limitation. On continuum, test functions justify the displayed derivative for locally Lipschitz cutoffs and smooth bounded transitions on compact prefixes, avoiding unproved shell traces.

For the previously proven low and high cutoffs Λ_l,Λ_h, choose monotone C¹ transition (h(r)=0) for r≤0, (3r²−2r³) for 0<r<1, and 1 for r≥1. Put χ_l=1−h(2λ/Λ_l−1), χ_h=h(λ/Λ_h−1), χ_m=1−χ_l−χ_h. Since Λ_h≥Λ_l, no negative mask or overlap of low/high support. This slightly **enlarges the middle** compared to the exact sharp receiver definition, while preserving the proof's paid low and high support conditions. \(∂_tχ_l=2λΛ_l' h'(2λ/Λ_l−1)/Λ_l²\), \(∂_tχ_h=−λΛ_h' h'(λ/Λ_h−1)/Λ_h²\). The code differentiates the actual cutoffs (including energy and Ψ) wherever the minimum/maximum branch is differentiable. At ties they are locally Lipschitz, with the chain rule a.e.; no universal jump omission.

Weight w=1/(1+Ψ). On Ω, Ψ′=F, so ((ws_i)'=w(F_i+M_i-\alpha a_i+5\mu z_i/3)-w²Fs_i). Outside Ω, (w'=0) a.e. including plateau contacts. The three receiver shares sum z_i=a_i=1, s_i=−2/3, and \(\sum M_i=0\). Thus migration and storage total exactly cancel; there is no newly available positive dissipation. Raw low/upper costs from existing gates remain valid with these nonnegative support-restricted weights.

## Exact high receiving net square

On χ_h>0, d≥0, so
[
 F_h=-2ν\int λχ_hd|\hat u-\hat N/(2νλ)|²dk+\int χ_hd|\hat N|²/(2νλ)dk.
]
Actual viscosity is used precisely once. For finite Galerkin, integrate this identity over active receivers; generated out-of-native-mode N has u=0, contributes nothing to F, and can be omitted from both cancelling square terms without changing the exact identity. Full out-of-native N is still measured separately to identify native-vs-full-PDE discrepancy. The low viscosity is not sign-definite: retain (F_l-R_{N,l}), along with (-2νc).

## Consequence and obstruction

With signed source ownership, integrate (wF_m) through one history. The integration of ((ws_m)') is bounded by endpoints, but migration (wM_m), normalizer covariance (w(\alpha a_m−5\mu z_m/3)), and (w²Fs_m) remain with exact signs. These terms can cancel only in the sum with other receivers; their exact local identities do not give a uniform time bound for the middle component. The identities permit stochastic-looking returns and arbitrary moving boundaries, not only monotone records. In the actual sharp gate no storage derivative was previously taken; the smooth partition is a distinct dynamic diagnostic, not a second ledger. In both cases the independent cumulative middle deficit remains **OPEN**.

## Actual audit protocol

Read immutable artifact ZIPs from original C12 accepted run 52195546466: N48-primary 18010652250, N48-half 18009754608, and N64-spatial 18010949299, with ZIP SHA256 verification and each full state SHA256 from original report. On states 0,.6,1.2,1.5, evaluate all native modes on a padding grid that contains quadratic products, with independent advective and rotational full Leray projection, and a complete trilinear paired transport via physical-space integration by parts. The exact negative high net square, actual sharp source and smooth storage, migration and normalizer all are separate signed quantities. No evolution is launched. The paired trilinear audit sums all native triple contractions by convolution, not an explicit list of every triple. Finite periodic Galerkin snapshot audit only; no all-time integral, no ℝ³ claim, no certification of future trajectory regularity. Existing original temporal and spatial gate is unchanged. The workflow retains every failed check.
