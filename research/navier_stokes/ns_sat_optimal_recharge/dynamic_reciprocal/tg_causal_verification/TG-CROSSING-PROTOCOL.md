# Taylor–Green brake verification: signed crossing protocol and comparison
Standard periodic Taylor–Green u=(sin x cos y cos z,−cos x sin y cos z,0), domain [0,2π]^3, volume-normalized, ν=.01. E₀=1/8, Z₀=3/4, P₀=0, D₀=.0225, H₀=−.0225. Initial negative H is *not* the later transition being investigated. NEMESIS actual pseudospectral run 51638993965 and independent MAC/Poisson run 51639090874; distinct discretizations, same physical initial data and intended dt=.004/.002. Pseudospectral accepted horizons are limited by the actual spectral guard; no extrapolation up to T=8. MAC native discrete enstrophy/pressure/energy balances are distinguished from reconstructed continuum diagnostics on the same staggered field.

## Exact diagnostic for the later positive-to-negative crossing
For full smooth incompressible NS, H=P−D=Z′/2, P=∫ω·Sω, D=ν||∇ω||². On the full periodic or rapidly decaying domain the original equations give
```
P′=||Sω||²−∫ω·Kω+2ν∫(Δω)·Sω+ν∫ω·ΔS ω,
D′=2ν⟨−Δu,−Δu_t⟩,
H′=P′−D′.
```
The last strain-diffusion integral in P′ vanishes on the full domain by the earlier exact identity; retain it as an independent numerical check, not as a physical sink. At a smooth transversal crossing H=0 with D>0, (P/D)′=H′/D; the signs of the actual signed terms determine whether P decreases, D increases, or both. This is a physical diagnostic at the crossing, not a proof that a later crossing must exist or persist beyond the actual simulation.

For an actual connected positive episode I=[a,b] with endpoints H=0, define F=H_+/(2 Z²). Exact F′+2J_+′=1_(H>0) H′/(2Z²) gives
```
4ΔJ_+,I = ∫_a^b P′/Z² − [D/Z²]_a^b −4∫_a^b D H/Z³.
```
For truncated endpoints retain −[F]_a^b on the corresponding 2J identity, equivalently −2[F]_a^b on the 4J expression. The last term has nonpositive sign on the episode but is the signed normalization of the *same* D derivative, not newly available physical dissipation. Boundaries between positive and negative episodes must remain. This is a complete signed accounting diagnostic to apply to actual measured episodes, not an O(1+L²) upper bound for combined production through arbitrary recharges. Prior record energy lower bounds and all unclosed extreme sources remain.

The companion script compares only exact shared accepted sample times, separately native and common reconstructed values. It lists actual per-step sign-change brackets, marks approximate linear within-bracket times only, reports whether a final downward crossing stayed nonpositive through the *accepted horizon*, never beyond it, and archives CSV/JSON/graphs. The signed pseudospectral bracket fields are linked to their actual full diagnostic output. MAC pressure square is from the independently reconstructed full retained modes; native Poisson pressure is separately reported. The stored workflow template is enabled only upon termination of the two parent batches (avoids wasting runners). More refined TG continuation remains independently controlled when parent runs hit resolution thresholds. No regularity claim rests on finite periodic computations.
