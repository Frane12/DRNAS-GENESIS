# Complete effective growth exponent normalization audit

26 Dec 2026 21:40. User requested actual physical α_eff and cumulative nonlinear production. **GLOBAL REGULARITY — OPEN**. No new J_E/A, no new 3/4 D3 debit.

## 1. Verified existing code, no paradox

Native compact_evolve_covariance.py (pinned ff399860efa0482835344de8a7b848df93a16310, causal_segment9): raw Z=||∇u||² (not half-enstrophy), D=ν||Lu||², H in log is sum λ Re(conj(û) û_t)=P−D=Z′/2, P=H+D, P2=GA=<N,L²u> (NOT P′), A′=2(P2−νB). Native Jprime=max(H,0)²/Z³. Accepted-step trapezoid dJ=h(d["Jprime"]+dn["Jprime"])/2; Jseg zeroed only as diagnostic integral at segment start, physical field/momentum not reset. Actual historical record carried separately. On equal .0001 old/new windows step counts5/10 and dt2 independent.

Use Y=P−νA=Z′/2, H_norm=Y/(2Z²) (normalization requested), Jplus′=Y_+²/Z³=4Z H_norm,+². If instead Y=Z′, multiply H_norm by2 and Jrate by4, but NEVER mix. If Zhalf=Z/2 other factors differ. H_ratio=A/Z³ from current spectral diagnostic is a separate quantity not the enstrophy source normalized H. All quantities below use raw Z and Y=P−D.

Actual previously accepted matched gate 52004961649; source log job160793680060 with actual N384/N384dt2/N448 frozen fields. Primary .08705→.08715 numerical endpoints (not direct derivative enclosures):
{
  "alpha_log_secant": 1.2082685211307398,
  "Y_growth_pct": 0.2791890102358918,
  "Z_growth_pct": 0.23100982983255136,
  "normH": [
    0.001225008648611536,
    0.0012227727621855154
  ],
  "normH_change_pct": -0.18252005229145718,
  "Jrate": [
    0.02825947174209166,
    0.02822145154828215
  ],
  "Jrate_change_pct": -0.13453964800368423,
  "rawP_growth_pct": 0.2791890766734584,
  "D_growth_pct": 0.6806643658410216,
  "D_over_P": [
    1.6548354264007046e-7,
    1.661460684716575e-7
  ],
  "relative_D_over_P_growth_pct": 0.4003575346631649,
  "n_growth_pct": 0.016416853159673117,
  "nu_j_growth_pct": 0.5182008769113899,
  "nu_j_over_n": [
    1.3646249651382993e-7,
    1.3714713112429036e-7
  ],
  "r": [
    0.15142836598142498,
    0.15155304362603725
  ],
  "Z_log_secant": 23.07434123466466,
  "Y_log_secant": 27.880000159674317,
  "Y_secant": 1516068.9250464495,
  "J_segment": 0.0000028240468638469917
}
Raw H/Y grows 0.279189%, raw Z grows 0.231010%; log-secant α_eff=1.20826852113 <3/2; normalized H falls 0.18252%, Jrate falls 0.13454%. Raw νA increases more rapidly than P, ratio D/P improves ~0.40036%, but D/P only ~1.66e−7. Protected νj/n likewise only ~1.37e−7, actual net n−νj stays >33.9. Numerical secant, not proof eventual braking. Jseg=2.82404686e−6 vs dt2 2.82404689e−6. The prior same-duration segment .08695→.08705 Jseg=2.82784450e−6. Thus fall reflects normalization, not duration or inconsistent powers. Complete signed source derivatives need actual N_t and N_tt, not treating GA=P′.

## 2. Exact α law and nonsingular regeneration

On Y>0, Z′=2Y>0,
 α_eff = d(logY)/d(logZ) = ZY′/(2Y²).
 (log Jrate)′=(2α_eff−3)Z′/Z,
 (log H_norm)′=(α_eff−2)Z′/Z.
Therefore 3/2 is critical for the instantaneous Jrate direction, 2 for H_norm direction; no statement about physical raw Y reversal.

For any smooth existing prefix with Z>0, q=Y_+/Z^(3/2) is locally AC and
 q′=1_{Y>0} [Y′−3Y²/Z]/Z^(3/2) a.e.,
 Jrate′=2Y_+Y′/Z³−6Y_+³/Z⁴.
The second identity holds classically wherever Y smooth, including Y=0 because y_+² C¹. At degenerate Y=0 no α division; no deleted incomplete episodes. For q_*>0, log(1+q/q_*) is AC with derivative 1_{Y>0}(q/(q+q_*))(α_eff−3/2)Z′/Z. Use exact signed integration, not sum of log q across zeros. Uniform control of its upper signed integral would bound q, but not currently proven.

## 3. Physical exact signed derivative

Let ω=curl u, G=∇u=S+Ω (S symmetric, Ω antisymmetric), material D_t=∂t+u·∇; K=∇²p pressure Hessian. D_t ω=Sω+νΔω, D_t S=−S²−Ω²−K+νΔS. Ωω=0 identically. Spatial transport integrates to zero on full R³ with justified decay or periodic box. Then P=∫ω·Sω and
 P′=∫|Sω|²−∫ω·Kω+ν∫[2(Δω)·Sω+ω·(ΔS)ω].
Trace split Δp=−|S|²+|ω|²/2, so signed pressure = (1/3)∫(|S|²−|ω|²/2)|ω|²−∫ω·K_dev ω. Visc terms by parts can also be −2ν∑∫∂aω·S∂aω−4ν∑∫∂aω·(∂aS)ω. Neither general sign assigned. Y′=P′−2ν GA+2ν²B. Hence
 α_eff=Z/(2Y²) times [|Sω|² integrated, full signed pressure, full signed viscosity production, −2νGA+2ν²B].
Threshold q′ sign corresponds exactly to full source Y′−3Y²/Z, not a local pressure sign. Geometric variance ∫|Sω|²=P²/Z+∫|Sω−(P/Z)ω|²; retain all terms jointly, no use of positive variance as brake.

For second rate define v=u_t=N−νLu, a=u_tt=B(v,u)+B(u,v)−νLv, b=u_ttt=B(a,u)+2B(v,v)+B(u,a)−νLa with B bilinear projected negative advection. Exact Y=<Lu,v>, Y′=||L^(1/2)v||²+<Lu,a>, Y″=3<Lv,a>+<Lu,b>. Thus
 H_norm′=Y′/(2Z²)−2Y²/Z³,
 H_norm″=Y″/(2Z²)−6YY′/Z³+12Y³/Z⁴.
Equivalent physical P″ with q_phys=Sω, dot=D_t:
 P″=∫[2 q_phys·dot q_phys−2 dotω·Kω−ω·dotK ω
 +ν(2 dotΔω·q_phys+2Δω·dot q_phys+2 dotω·ΔS ω+ω·dotΔS ω)].
 dot q_phys=(dot S)ω+S dotω, dotΔ f=Δdot f−Δu·∇f−2∑∂a u·∇∂a f; dotK=∇²p_t+u·∇K where Δp_t=−2tr[(∇u)(∇v)]. Exact full Poisson not a local trace closure. A″=2||Lv||²+2<Lu,La>. These give all required derivatives from actual field under smoothness before candidate endpoint. Do not equate finite difference of raw Y with exact Y′/Y″ or use P2=GA as P′.

## 4. Actual sufficient targets and remaining obstruction

Since U′=−2νZ, ∫Z≤U0/(2ν). On Y>0 log Z derivative=2Y/Z and otherwise positive derivative zero. Cauchy:
 log(M/M0) ≤∫(log Z)′_+ =2∫ sqrt(Jrate) sqrt(Z)
 ≤2[∫Jrate ∫Z]^.5.
Thus uniform finite ∫Jrate (equivalently Jplus) on full same-fluid history would bound M and ensure standard H1 continuation. Uniform q=Y_+/Z^(3/2)≤C(u0,ν,T*) is sufficient (stronger). A still weaker direct route: if Y_+≤C Z² φ(log(M/M0)) with positive nondecreasing φ satisfying ∫^∞dℓ/φ(ℓ)=∞, then on record support L′≤2C Z φ(L); integrate energy clock to bound L. No ratio at zero and no presumption of monotone Y. This restates actual sufficient energy-clock relation; no new proof. The data-dependent uniform bound cannot be inferred from isolated α<3/2 or finite numerical recovery. Existing signed HHHH higher-memory and unbounded K_rec gaps remain. All thresholds and storage/forcing conventions now explicitly reconciled.
