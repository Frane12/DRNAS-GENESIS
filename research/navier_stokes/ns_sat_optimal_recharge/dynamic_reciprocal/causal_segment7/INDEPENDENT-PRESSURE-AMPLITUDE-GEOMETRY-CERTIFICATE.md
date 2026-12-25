# Independent certified pressure amplitude versus normalized geometry

Use adaptive same-solution local periodic certificate at commit 3127d68d2e2140a727c7f44e24fa55704ddaa18a and exact Qp low coefficients from 3ac0b0857ecd74d942a0c104ca1549878a21f681. Add W=2Qp/3 and its actual derivative to every signed slab. Quartic diagnostic Qp=||trG²||₂² has absolute coefficient majorant A1⁴, state error≤4U1³ε1 and directional derivative error≤4(3U1²ε1 F1+U1³δ1) where δ bounds F(u)−v_t, so full residual correction included. Derivative polynomial is center derivative plus this directional error; tail starts n≥9 and includes derivative n factors. No need to impose instant pressure sign, no spatial mode pruning.

All 24 actual same-history slabs through .012 at σ0=.4:
W∈[15.30219419896,15.43229168124] (preview), W′∈[−11.24435886045,−10.24979115922]. Thus actual Frobenius pressure amplitude decreases strictly.
Π=−∫ωᵀK⁰ω>0, normalized correlation γ=−Π/(Z√W). Exact Z-weighted, pressure-amplitude-normalized scalar, NOT a pure eigenvector angle, not necessarily ≤1. Its derivative multiplied by positive Z√W:
 B=−Π′+Π(2H)/Z+ΠW′/(2W).
On each certified slab use exact Π lower/upper, Π′ upper, W lower, W′ lower; previously certified H≥.249, Z≤378497/50000; since W′<0, use Π upper in last signed term. Exact global B lower >5.6811. Since W<16, γ′≥B/(4Zmax)>0.18762>17/100. So both pressure amplitude and this normalized geometric correlation change; the decline in weighted Π is not solely pressure-amplitude loss. No assertion all vortex lines/eigenvectors rotate uniformly, no universal sign, no R³ or future turn proof.

Replay: git show 3127d68d2e2140a727c7f44e24fa55704ddaa18a:research/navier_stokes/ns_sat_optimal_recharge/dynamic_reciprocal/causal_segment7/verify_signed_constituent_curvature.js > root_signed.js; node verify_pressure_amplitude_geometry.js root_signed.js degree6_center_pressure_amplitude_low_verified.json. Root H≥.249 on these slabs is a separately verified exact input; Z upper follows its H≤.31 and Z'=2H.
