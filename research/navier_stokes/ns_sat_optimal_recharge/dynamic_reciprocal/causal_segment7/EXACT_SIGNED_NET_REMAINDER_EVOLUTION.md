# Exact signed evolution of the fresh net record remainder

26 December 2026. Scope: one nonzero smooth solenoidal unforced Navier–Stokes trajectory on R³, ν>0, on its existing smooth strip, with the normalization and ownership in f47c593c901be787039e3ce527e254d9f42c533c. This note gives exact identities on the true remaining source and does **not** close its uniform integral. It does not assert raw C4 or higher moment boundedness, or spend any of J_E/A or ¾D3.

U=2E, Z=||∇u||₂², A=||Lu||₂², B=||L^(3/2)u||₂², L=−Δ; P=<N,Lu>, T=G_A=<N,L²u>, projected N=−𝓟(u·∇u). On nonzero smooth field, all U,Z,A positive (no minimum wave number used). Put
```
p=P/Z, g=T/A, b=B/A,
c=Z/U, m=A/Z, γ=c/m=Z²/(UA), δ=1−γ,
Δ=m−c, V=b−m,
j=J_E/A=V+Δ²/m=b−2c+cγ,
s=νc(3−γ), n=g−s.
```
The true fresh net source is n only where its slack s has not already been allocated. Do not apply a fresh s debit to a sector with earlier slack ownership. Nonzero R³ field has strict 0<γ<1 by spectral Cauchy, with Δ,V≥0 (no uniform Gram gap required for the following equations).

## 1. Exact signed physical moment evolution

```
U′=−2νZ,
Z′=2P−2νA,
A′=2T−2νB,

c′=2c(p−νΔ),
m′=2m(g−p−νV),
γ′=2γ[2p−g+ν(V−Δ)],
g′=T′/A−2g(g−νb).
```

All follow by differentiating the physical ratios. No dependence on raw C4 in these ratio identities. T′ is evaluated as the full NS material trilinear derivative, with pressure and deformation and the common cubic diffusion integration-by-parts cancellation from fb02e88b14caf76dead46a20323a92fb60ed4fcb. Equivalently T′=<N_t,L²u>+<N,L²u_t>, N_t=Bcal(u_t,u)+Bcal(u,u_t), Bcal(v,w)=−𝓟(v·∇w), u_t=N−νLu. This is an exact smooth-prefix derivative, not a uniform estimate; no L∞ Leray bound. In particular signs of material pressure and deformation are not replaced with absolute values.

Consequently
```
s′ = 2νc[3δ p + γg − ν(3−2γ)Δ − νγV],
n′ = T′/A − 2g² + 2νg(j+2cδ)
     − 6νcδ p + 2ν²c[(3−2γ)Δ+γV].
```
To verify the combined g coefficient, b−cγ = j+2cδ. The apparent −2g² is a normalization term coupled to +2νg(j+2cδ); it is not an independent physical dissipation. The actual higher gradient and pressure responses remain in T′. The terms involving Δ,V in this expression are nonnegative, whereas −6νcδp reverses sign with P. Thus neither n′ nor its physical component signs can be prescribed by nonnegativity of spectral variance. No automatic self-braking follows.

## 2. Causal record effect and exact log account

There is a second exact reduction in the *unweighted* source:
```
n = (log(AU))′/2 + νj.
```
Indeed g=(log A)′/2+νb and (log U)′/2=−νc. For M=sup_{s≤t} Z(s), K=UA/M², X=M/M0,
```
n dt = (1/2)dlog K + dlog X + νj dt .
```
For any compact smooth prefix M is AC, and dM is supported almost everywhere on the actual growing records, where K>1 by strict R³ spectral Cauchy. On Ω_K={K>1}, using the AC chain rule for positive part, exactly
```
∫_{Ω_K∩[0,t]} n ds
   = ½[ (log K(t))_+ − (log K(0))_+ ] + log X(t)
     + ν∫_{Ω_K∩[0,t]} j ds .
```
This holds for infinite visits or an incomplete final interval. It identifies *why* naive telescoping is dangerous: the record logarithm and the genuine j cost are nonnegative on the right, and K terminal may be unbounded. It is not a bound of n. When restricting to the fresh uncovered set, the derivative of log K is no longer the full endpoint difference; retain all contributions from the complementary mask as in the exact ownership audit f47c593. No boundary term is to be discarded on the basis of endpoint positivity. Do not apply this identity as a new independent debit to the old J_E/A.

On the true growing-record set let σ=M′/(2νA)≥0. Then p=νm(1+σ). For P>0 use the joint signed coefficient η=(1−r)ell/m, with g=ηp exact. Define β=γ(3−γ). Then
```
n = νm[(1+σ)η−β]
  = (η/2) M′/M + νm(η−β).
```
The true instantaneous net sign threshold is (1+σ)η=β, **not r=1**. Retain the common source on both sides. No statement that this threshold is reached or invariant. The equality extends to integrations over any measurable subset of the actual growing record; no divisions at P=0 because P>νA there. At P≤0 use g=T/A and the uncut signed n; do not extend the ratio r into that sector.

This decomposition can be used to diagnose actual relative response even if r remains below 1. The residual net positive part on the fresh true record is νm[((1+σ)η−β)]_+. Current ordinary and weighted clocks, however, do not provide an unconditional integrable bound of this quantity, nor of the fresh off-record parts of Ω_K. The known source-only selectors remain sufficient and must have disjoint ownership. Do not replace the required unweighted inequality with a circular statement about K or M, or mistake these exact log identities for proof of uniform boundedness.
