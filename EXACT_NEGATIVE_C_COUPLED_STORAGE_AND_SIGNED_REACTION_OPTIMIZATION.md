# Negative C coupled storage: exact signed mean, favorable scalar reaction, and no free net gain

Status: PROVED identities and scalar reaction selectors. OPEN cumulative projected forcing / actual α closure. No new J_E/A, no D3 debit.

Raw U=||u||²,Z=||ω||²,A=||∇ω||²,c=Z/U,K=UA/Z²,r=UZ/ν⁴, d0=U²/(2ν²Z³), d_H=cd0, s=log(U0/U), χ=UY/(νZ²), π=p_e/(νc)=K+χ. q=Sω, p_e=P/Z, v=q-p_eω, C=<L^(-1)ω,q>, p_m=C/U, x=C/(νZ), δ=x−π, w=q-p_mω, H=∇L^(-1)w, G=∇L^(-1)ω, η=d_H||H||², ζ=d0||v||². F=∇p_NS⊗ω+2νΣ_j∂j u⊗∂jω. All inner products real; material transport has divergence-free u.

## Exact mean commutator

From q_t and ω_t compute
 C'=||L^(-1/2)q||²+J_c+<F,G>−2νP,
 J_c=2<GS,∇L^(-1)q>=2<GS,H>−2p_m C.
The last equality uses the exact <GS,G>=−C, and ∇L^(-1)q=H+p_mG. Thus in s-time
 x_s+χx=η−x²/2−π+J,
 J=d_H[2<GS,H>+<F,G>].
Here η+x²/2=d_H||∇L^(-1)q||², and d_H times −2p_mC equals −x². Every sign follows from actual NS equation without replacing F by absolute norm.

The exact centered H^-1 equation is
 η_s+(1+2χ+x)η+ζ+(x−π)²/2=S0,
 S0=(d0/ν)(<H,F>+<HS,H>).
No assumption x,χ,π nonnegative. Let y=(-x)_+, AC on smooth prefixes. On x<0,
 y_s+χ y=−η+y²/2+π−J.
At x=0 chain rule for y² is globally C¹; no jump or division by y.

## Coupled storage with variable coefficient

For a≥0 AC in s, set B_a=r²(η+a y²/2). Since r_s/r=χ−1, exact on x<0:
 B_a,s+r²R_a=r²[S_a+(a_s/2)y²],
 R_a=3η+ζ+π²/2+(a−1)yη−(a−1)πy+(a+1/2)y²−a y³/2,
 S_a=S0−a y J
 =(d0/ν)[<H−aνcyG,F>+<HS,H>]−2a y d_H<GS,H>.
The pressure/mixed tensor is paired ONCE with H−aνcyG. Keeping signed J is compulsory. On x≥0, y=0 and the actual reaction is (3+x)η+ζ+(x−π)²/2, not the x<0 formula with π²/2; S_a=S0. Across contacts B_a is AC, no boundary jump for AC a. A BV/piecewise-a choice would require its true storage jump as well.

## Favorable reaction sectors and optimization

The full square on x<0 is exact:
 R_a=ζ+(π−(a−1)y)²/2+3η+a(4−a)y²/2+y[(a−1)η−a y²/2].
Consequently for any constant a>1 and 0≤k<3,
 η≥ρ_a(k) y²,
 ρ_a(k)=max{a/[2(a−1)], a(a−4)/[2(3−k)]}
implies R_a≥ζ+(π−(a−1)y)²/2+kη. This needs no sign restriction on π and no division near y=0. The first entry makes the cubic block nonnegative; the second makes (3−k)η+a(4−a)y²/2 nonnegative. If 1<a≤4 the second entry is nonpositive. For a>4 it is increasing and eventually diverges; the first entry decreases on a>1. The unique optimum for this simple two-block sufficient criterion is therefore
 a_k=(5+sqrt(21−4k))/2,
 ρ_k=a_k/[2(a_k−1)].
Indeed equality of entries is (a−1)(a−4)=3−k. For k=0, a=(5+√21)/2 and ρ≈0.632; for k=1, a=(5+√17)/2 and ρ≈0.640. These decimal displays are previews; the formulas are exact. At k=3 use a=4, giving η≥(2/3)y² and preserving all 3η. This is a genuine expanded algebraic favorable sector, not proof actual cumulative source is paid. It can be checked together with the old Gram constraint δ²≤2(K−1)η and x=−y, i.e. (π+y)²≤2(K−1)η.

For a fixed state the scalar reaction is affine in a; its a coefficient is y g, g=η−π+y−y²/2. If restricted a to [a_lo,a_hi], its largest value is at a_hi when g≥0, a_lo when g≤0. But selecting such a state-dependent endpoint without derivative/jump terms is invalid. More importantly the actual source is affine in the same a.

## Exact net obstruction (no manufactured dissipation)

The true difference of reaction minus source is
 (R_a−S_a)−(R_0−S_0)=a y(g+J)=−a y[y_s+(χ−1)y]
on x<0. Hence with r² and the mandatory a_s term,
 r²[(R_a−S_a)−(R_0−S_0)−a_s y²/2]=−(r² a y²/2)_s.
This is the original exact storage transfer, not independent damping. It extends a.e. to all history (both sides vanish on y=0 except proper endpoint storage accounted for). An adaptive choice based on the actual signed coefficient g+J merely tracks the derivative of the negative mean storage. Thus no strict cumulative improvement follows from optimizing R_a alone unless its actual paired forcing is bounded on the same history.

Near y=0 use homogeneous inequality η≥ρ y² rather than quotient η/y²; for y>0 the quotient is meaningful but its derivative brings η_s,y_s and the same J and S0. Negative-C can persist; no uniform return or upper y, r or K has been assumed. The residual source contains actual pressure, strain and commutator. Existing finite energy does not directly bound its normalized signed integral. Any further closure must retain that exact joint source and all endpoints, no double spending. GLOBAL REGULARITY — OPEN.

## Ratio dynamics without threshold singularities

For constant ρ≥0 define D_ρ=η−ρy² on all history, continuous and AC. On x<0 substitution of both exact evolution equations gives
 D_ρ,s+[1+2χ−(1+2ρ)y]D_ρ
 =2ρ² y³−ρ y²−2ρπy−ζ−(π+y)²/2+S0+2ρ y J.
On x≥0, D_ρ=η and obeys the prior full centered equation; no division by y at contact. Thus at D_ρ=0 the favorable ratio can be tested using the exact boundary derivative, not an assumed inward sign. For y>0, h=η/y² satisfies
 h_s=−h+2h² y−2hπ/y−[ζ+(π+y)²/2]/y²+S0/y²+2hJ/y.
Both the χ factors and linear hy terms cancel exactly. Neither remaining signed forcing nor the boundary condition has a proven uniform sign. The quotient is not used near y=0. This temporal relation does not assume a return to the favorable ratio or replace the cumulative target.

## Clean R2 adverse covariance mask

Set a=2. Then
 R2=(3+y)η+ζ+(π−y)²/2+2y²−y³.
Thus for y>0, R2<0 requires y>2, η/y²<(y−2)/(y+3), and by actual covariance, 2(K−1)y²(y−2)>(π+y)²(y+3). The Gram cap also imposes L≥y²/2+(π+y)²/[2(K−1)]. These are necessary, not sufficient, for actual adverse dynamics. Without assuming π sign, covariance implies the sharpened bound (π−y)²/2≥(2y−sqrt(2(K−1)η))_+²/2.

On active χ≥1, use π=K+χ and t=K−1>0:
 η≥(t+1+χ+y)²/(2t)≥2(y+1+χ),
by exact completion or AM–GM. Therefore
 R2≥ζ+(π−y)²/2+(6−y)(y²+2y+2)+2(χ−1)(y+3).
The factorization −y³+4y²+10y+12=(6−y)(y²+2y+2) is exact. Consequently all y≤6 on active mask are favorable; actual R2<0 implies y>6. Stronger still, use actual π,K,ζ in the exact lower bound R2≥(3+y)(π+y)²/[2(K−1)]+ζ+(π−y)²/2+2y²−y³. This is a genuine enlarged favorable scalar selector, but the paired pressure/strain source is still retained and requires cumulative control. No uniform bound on y, K, U or renewed history assumed.
