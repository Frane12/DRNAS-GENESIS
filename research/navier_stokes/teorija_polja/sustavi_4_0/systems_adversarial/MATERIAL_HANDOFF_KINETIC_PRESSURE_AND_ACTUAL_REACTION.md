# Material handoff versus apparent migration: full kinetic, enstrophy and three-axis balances

2027-01-01. Exact identities for smooth unforced incompressible NS, followed by new finite periodic full-field controls. Same initial irregular field as a2d6bc2; no reset, no independent donor forcing. GLOBAL REGULARITY OPEN; ¾D₃ untouched.

## Exact material and moving-zone laws

For the true fluid map X(a,t), J=∇_a X, J'=∇u J, det J=1. Let V(t)=X(V0,t), one of three initially disjoint material cubes, or a translating observation cube of the same volume at a tracked Eulerian maximum. For a scalar h and boundary speed v_b,
```
d/dt ∫_V h = ∫_V D_t h + ∫_∂V h (v_b−u)·n.
```
The last term vanishes for a material body; the transformed area vector is cof(J)n₀ dA₀. All fluxes signed, all three directions. For Z_V=∫_V |ω|²/2 and K_V=∫_V |u|²/2:
```
Z_V' = ∫_V ω·Sω − ν∫_V |∇ω|² + ν∫_∂V ω·∂nω + relflux_Z,
K_V' = −∫_∂V π u·n − ν∫_V |∇u|² + ν∫_∂V u·∂n u + relflux_K.
```
Finite Galerkin defects are included separately as ∫ω·curl e and ∫u·e, where e is the full unprojected momentum residual. No independent pressure work on Z: pressure affects the deformation history. The sum of kinetic pressure work over a partition into material bodies and the actual complement is zero, but it does not identify a directed A→B transfer.

At ρ=|ω|>0, ξ=ω/ρ, α=ξ·Sξ, b=(I−ξξᵀ)Sξ, A=∇u=S+O. Set d=P⊥νΔω/ρ, h=P⊥curl e/ρ, B_g=−S²−O² and E_s=sym∇e. The exact material reactions, including all axes, are
```
D_t α = 2|b|²+ξ·B_g ξ − ξ·Hπ ξ
              + ν ξ·ΔS ξ +2b·d + ξ·E_s ξ+2b·h,
D_t (|b|²/2) = b·[B_g ξ+(S−αI)b] − b·Hπ ξ
              + ν b·ΔS ξ+b·(S−αI)d + b·E_s ξ+b·(S−αI)h.
```
For a translating cube the boundary flux of α and |b|²/2 must also be retained. Split π into π_far=uniform spherical ball average at radius .75 and π_near=π−π_far, with exact Fourier multiplier 3 j₁(.75|k|)/(.75|k|). This is the same full pressure including its trace. It is not a permanent source label or a claim that one region contributes exclusively to another.

## Full 3D periodic control

N32 and N48, same scale/reference Fourier field, RK4 dt=.0025, N48 half dt=.00125, T=.12; Gaussian material cube quadrature orders 3,4,5 and half-width .25. Tracking of the three maxima is continuous, no relabeling on switch. Material positions and J are integrated at the actual velocity RK stages. Cubic periodic interpolation on padded polynomial velocity and derivatives, full pressure reconstructed on pad, true numerical Galerkin residual included. All data finite period only; not a continuum solution certificate. Cubes A,B,C are initially separated; incompressibility gives disjoint material images. All pressure and velocity from same whole torus; complement can be accounted by subtraction.

Peak A 5.008790→4.855298; peak B 4.711377→5.077077; actual switch in [.060,.065]. Core question: was B opened by the pressure near takeover, or already a favorable receiver? FILLED by actual material samples, not peak values alone.

N48 half-step q5, volume-normalized (equal initial volumes) integrals over [0,.12]:

| Quantity | Material A | Material B | Material C |
|---|---:|---:|---:|
| ΔZ mean | −1.005030 | +1.234167 | −.611270 |
| local production ∫ωSω | −.580747 | +1.727022 | −.204686 |
| viscous internal loss | −.072257 | −.083039 | −.068124 |
| viscous boundary flux of Z | −.352035 | −.409840 | −.338420 |
| ΔK mean | −.019456 | +.014531 | −.016749 |
| pressure kinetic boundary work | −.0098724 | +.0291091 | −.0106844 |
| α initial | −.170997 | +.788414 | −.015892 |
| α final | −.314750 | +.670554 | −.176632 |
| full near pressure contribution ∫D_t α | −.094978 | −.117524 | −.125996 |
| full far pressure contribution ∫D_t α | −.111264 | −.027337 | −.083446 |
| near pressure contribution ∫D_t(|b|²/2) | +.030426 | +.043053 | +.011253 |
| far pressure contribution ∫D_t(|b|²/2) | +.000235 | +.021253 | −.002431 |

**Physical result:** B is already favorably stretched at the initial time; its actual material α then decreases on all sampled nodes, even as its enstrophy grows. Both near and far pressure act negatively on α on every sampled B slice. They act positively on turning on all sampled B slices while |b|² actually decreases (1.066893→.856927) from the other signed terms. B has net outward diffusive Z flux, not a net inflow from A. Yet B receives mechanical kinetic energy through the full pressure boundary work (+.029109); the total existing viscous kinetic balance is negative (−.030471+.015894). The pressure-energy source and the pressure reaction of α are different measures and have opposite signs here. The pressure contributions of A and C sum to −.020557, but that is not direct A/C→B provenance: the actual whole complement has total balancing negative pressure work, corresponding to −.008552 when expressed per initial cube volume. All three groups plus complement sum zero by the full pressure identity. No gross bidirectional flux exclusion follows from a net sign.

Moving observation A appears to improve α (−.170997→approximately −.03281), while the same material A loses α. Its actual moving-boundary α influx is +.269599, against negative material change. Corrected α/turn/energy flux identities match; without relative transport there would be a false inference.

N48 half-step q5 material detJ error ≤5.92e−13 (integration/interpolation, not a rigorous area bound). Across six bodies, time-trapezoid endpoint residuals ΔZ ≤5.5e−5, ΔK ≤2.35e−6, α ≤4.82e−5, |b|²/2 ≤2.04e−5. N48 q4 vs q5 B ΔZ differs ~4.0e−5; B pressure kinetic work differs <1e−6. N32 independent controls of α and pressure agree in sign and close magnitudes, but coarser diffusion quadrature error larger. No uniform error bound near a singularity. Raw traces and original code in material_handoff_control.

Conclusion: in this particular trajectory, the later receiver did not first need pressure to open favorable α, and takeover was not a net diffusive donation from the old peak. The full fluid simultaneously exchanges mechanical energy and changes its orientation, so no universal causal order is inferred. A source-resolved pressure stress partition and multiscale material ensemble (not an isolated pair) are the next physically legal test. No global proof or additional reserve.