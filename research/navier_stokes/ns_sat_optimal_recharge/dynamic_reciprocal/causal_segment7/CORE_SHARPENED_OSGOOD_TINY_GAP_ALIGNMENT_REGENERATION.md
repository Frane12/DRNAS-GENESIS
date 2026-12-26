# CORE sharpened Osgood complement: large geometry with tiny gap/alignment, and actual efficiency reactivation

## Exact algebra on genuine growing records
U=||u||²,Z=||∇u||²,A=||Lu||²,P=<N,Lu>,Y=P−νA, p=P/Z, m=A/Z,c=Z/U, Krec=UA/M². At record M=Z, K=Um/Z, δ=1−c/m=1−1/K. W_E=A−Z²/U=Z(m−c)≥0. If δ=0 then P=<N,(L−c)u>=0 by exact energy orthogonality, hence Y=−νA≤0; no ratio division needed there. On growing records Y>0, δ>0 and
    |p|≤ C_B √Z m^(3/4)√δ
from energy-orthogonal Bessel and ||N||≤C_B Z^(3/4)A^(1/4). Let η=p/den, ην=νm/den, εnet=η−ην>0 where den=C_B √Z m^.75√δ. Exact
    Ggeom=m δ² K²/U²=Z K(K−1)²/U³
    h=Y/Z²=C_B Ggeom^(1/4) εnet
    εnet=Y/(C_B Z^(3/4) A^(1/4) sqrt(W_E)).
Do not impose a fixed lower bound on δ or η. Under amplitude-time scaling u→s u(s t), ν→sν, δ,K,η,ην invariant, Ggeom↦s^(−4)Ggeom,h↦s^(−1)h. Under fixed-ν parabolic scaling u_λ=λu(λ²t,λx), δ,K,η,ην invariant, Ggeom↦λ⁴Ggeom,h↦λh.

## 1. Actual near-single-shell, tiny alignment, positive net and large geometry
Exact periodic unforced 2D3C shear: advector i b e1 at p=(0,1,0) and conjugate; passive i e3 at k=(m0,0,0), i e3 at q=(m0,1,0), conjugate negatives. m0 positive integer. Full NS pressure zero in base, passive recurrence C_j′=m0 b(C_(j−1)−C_(j+1))−ν(m0²+j²)C_j, b′=−νb. At t0 C0=C1=1, all other passive zero.
    U=2(2+b²)
    Z=2(2m0²+1+b²)
    A=2(m0⁴+(m0²+1)²+b²)
    P=(λ_q−λ_k)·2m0 b=2m0 b>0.
Four generated passive N coefficients at j=−1,0,1,2 are −m0 b,−m0 b,+m0 b,+m0 b, so ||N||²=8m0²b². Pick integer n→∞, m0=n⁴,b=1/n, ν_m=κ b/m0³, fixed 0<κ<1/2. Then
    νA/P→2κ<1, Y>0 (true growing initial record)
    K→1, δ~b²/2→0, m~m0²
    Ggeom~const m0² b⁴→∞ (m0² b⁴=n⁴)
    p~b/(2m0), den~√2 C_B b m0^(5/2)
    η~(2√2 C_B)^−1 m0^(−7/2)→0, ην/η→2κ,
    h~const b/m0³>0.
Actual energy-centered alignment χ_P=P/(||N|| sqrt(W_E))~1/(2m0² b)→0; simultaneously normalized nonlinear ||N||/Sobolev upper~b/m0^(3/2)→0. Thus not only η but both factors can be tiny while actual net remains positive. All relative estimates from explicit exact moment sums. Strict signs persist for nonzero short actual intervals.
Tiny genuine 3D pressure perturb per m0 preserves strict moment and gap asymptotics. True compact solenoidal R³ localization of each smooth periodic profile with arbitrarily accurate intensive moments/jets (finite packet/flat-core method previously proved) retains every strict sign; choose approximation relative error much smaller than b² and P. In local volume V_m, quadratic/cubic moments ~V_m multiples; Ggeom_loc ~m0² b⁴/V_m², η_loc ~m0^(-7/2)/√V_m, χ_P invariant in flat-core limit. To FIX ν*=specified and U*=specified across these different data, amplitude-time s=ν*/ν_m~m0³/b, then parabolic λ=s² U_loc/U*. Result Ggeom_final~m0^14 V_m²→∞, δ→0, η→0, ην/η→2κ, and h_final stays positive order one. No universal exclusion of actual growth merely from small δ or small alignment. This is not a same-data divergent record sequence; physical intervals vary.

## 2. Simultaneous small δ / tiny η / arbitrary large geometry AND local actual regeneration of εnet
Use εnet positive above and logarithmic derivative on active records:
    ℓ′=(log εnet)′=Y′/Y−(3/4)Z′/Z−(1/4)A′/A−(1/2)W_E′/W_E,
    W_E′=A′−2cZ′+c²U′.
This is exact moment derivative, no new functional debit. Construct base field with ℓ′<0, Y>0, δ arbitrarily small. Start explicit Euler shear snapshot u=(sin y,0,sin(x−T sin y)), T≫1 finite. Active normalized moments
   U_a=1, Z_a=1+T²/4, A_a=1+3T²/4+3T⁴/16, Y_a=T/4,Y′_a=1/4
at ν=0 snapshot. Add far-separated single-shell λ=1 shear carrier with energy R≫T⁴; at ν=0 carrier stationary (P=0), U=Z=A=R. Summed moments:
   W_E=A_total−Z_total²/U_total→ A_a−2Z_a+U_a=T²/4+3T⁴/16 as R→∞,
   W_E′→A_a′−2Z_a′=T/2+3T³/4.
Then g=Z′/Z→0, A′/A→0, ℓ′→1/T−(1/2)(T/2+3T³/4)/(T²/4+3T⁴/16)
   =−(3T/4)/(1+3T²/4)<0 exactly.
δ=W_E/A_total→0, η and εnet ∼ const/(R T)→0. Choose T large first, R huge finite, then common positive ν sufficiently small that carrier viscosity νA is negligible vs positive Y; all strict instantaneous jet inequalities stable. Use flat-core compact R³ localization of both finite profiles (analytic active snapshot approximated by finite Fourier truncation), same common volume normalization and transition error tiny relative W_E and Y, then spatially separate to make full Leray jet cross terms negligible. This gives fixed compact base A0 with strict Y>0, ℓ′<0, arbitrarily small δ and η. W_E/Y~T³ remains arbitrarily large up to controlled common normalization.

Use fixed compact pressure-bearing B0 from previous exact α jet note, periodic precursor (3 sin z,sin x,sin y+sin x cos y−cos2x sin y), exact ν=0 Y′=111/16,Y″=3/4 (small positive ν strict), flat-core compact localization. A′_B,A″_B finite. Choose T sufficiently large and R≫T⁴, ν sufficiently small, that
   C1=Y′_B/Y_A−β_A A′_B>0,
   C2=Y″_B/Y_A−β_A A″_B>0,
   β_A=1/(4A_A)+1/(2W_EA).
Indeed Y_A~T, W_EA~T⁴, A_A≈R (times same normalization), so β_A Y_A→0 for large T. All choices fixed before N.

Take N copies of A0 mutually far translated plus B_λ=λB0(λ(x−x0)), λ=(N s)^(1/5), s in compact positive interval. As in previous α proof, for fixed N/compact λ interval choose separations so all full Leray temporal cross jets (including derivatives through third) arbitrarily small uniformly; induction uses product decay under far translations in high Sobolev, projection bounded, translation invariance. Raw Z,A,U,Y,W_E normalized by N tend corresponding A0 values (B contributions lower order); A′,Y′ normalized have added s A′_B,s Y′_B. W_E′ normalized includes s A′_B, because Z′ and U′ high contributions lower order; c and its first derivative bounded. Thus
    ℓ′(s)→ℓ′_A+s C1.
Choose s_−<−ℓ′_A/C1<s_+, actual exact signs straddle for N large/separation large. On same compact interval the next time derivative
    ℓ″(s)=s λ² C2+O(1)+o(λ²)>0,
because A″,Y″ high contributions scale λ⁷/N=sλ²; W_E″ leading A″ term, remaining derivatives involve bounded lower normalized jets (Z″ etc scale λ⁵/N), and nonlinear products of first derivatives bounded. Continuous IVT on actual compact solenoidal family yields exact ℓ′=0 datum with ℓ″>0,Y>0, δ small. Choose nearby parameter with ℓ′(0)<0 arbitrarily close to zero; true local smooth NS continuous dependence ensures ℓ″>0,Y>0, hence ℓ′ crosses zero to positive on SAME fluid, εnet decreases then grows. No ratio at zero Y, no reset, no assumption of eventual crossing. This is one actual local reactivation, not a proof of arbitrarily many identical regenerations.

At these growing records δ≈base arbitrarily small, η~N^−1/2 times base (P~N, denominator Z^.75 A^.25√W_E~N^1.5), ην/η still small, Ggeom before final normalization ~N^−2. Fix target viscosity by amplitude-time (common scale chosen after base ν), then fix energy U* by total parabolic scale λ_tot~N. Ggeom_final~constant N²→∞ while δ small, η tiny, εnet>0, actual reactivation maintained (time rescale preserves derivative signs). h_final order one locally. Thus large geometric factor, tiny but positive alignment/viscous excess and actual temporal regeneration coexist on genuine finite-energy pressure-bearing R³ histories at fixed U*,ν*. All finite different data; not a same-data divergent record clock.

## 3. Necessary cumulative clock, sufficient complement, strict boundary
On genuine growing record, Lg=log(M/M0), exact
    Lg′=2Z h =2 C_B Z Ggeom^(1/4) εnet.
All M′ supported on such records (a.e.). Finite energy gives ∫Zdt<∞. Hence an unbounded record requires divergent signed transformed action ∫_record Z Ggeom^.25 εnet dt (εnet>0 there); bounded upper h would already exclude it. A sufficient source-only Osgood envelope Ggeom^.25 εnet≤g(Lg) with positive g and ∫^∞dL/g(L)=∞ gives contradiction to finite ∫Z by change of variable. Conversely, along unbounded record any such envelope must fail or have finite Osgood integral. Since η≤1, positive net≤1, bounded Ggeom would also suffice. But neither δ nor η individually needs a fixed positive lower bound: their compensated product governs actual clock. The finite adversarial families above realize large geometry, small gap and alignment, positive viscous excess and local regeneration simultaneously; they do NOT realize fifth condition divergent transformed record clock on ONE fixed datum. No proof of infinite repeated reactivation, no cumulative regularity claim. All J_E/A and 3/4 D3 unchanged.
