# Three-axis peak diffusion and solenoidal compatibility of orientation
2027-01-01. Companion to e2edd8cf. Full same 3DNS, smooth prefixes, at any nonzero spatial maximum of ρ=|ω|. No energy-ledger assumption. GLOBAL REGULARITY OPEN.

## Exact decomposition in a frozen orthonormal frame (DOKAZANO)
At the point choose e3=ξ=ω/ρ, e1,e2 any orthonormal tangent axes, frozen for the spatial differentiation at that point. Because |ξ|=1, ξᵀ∇ξ=0. Since div(ρξ)=0 and ∇ρ=0 at the peak, div ξ=0. Therefore the local derivative matrix is exactly
  ∇ξ = [[a,b,c],[d,−a,e],[0,0,0]].
The physical directional diffusion in the vortex-magnitude equation decomposes orthogonally:
 |∇ξ|² = [2a²+(b+d)²/2] + [(b−d)²/2] + [c²+e²].
These are, respectively, tracefree deformation of directions within the transverse plane, rotation within that plane, and bending of the vortex direction along itself (|ξ·∇ξ|²). The first two bracketed values are invariant under any common change of orthonormal tangent basis; the last is a vector norm. No single Cartesian component can be substituted for all three.

Let Cρ=−∇²ρ/ρ, positive semidefinite at the peak. From div ξ=−ξ·∇logρ, differentiating at ∇ρ=0 gives
  ∇div ξ=Cρ ξ,
  ξ·∇div ξ=ξᵀCρξ≥0,
  tr Cρ = ξ·∇div ξ + tr(P⊥ Cρ).
Hence the longitudinal magnitude curvature is itself a derivative of orientation divergence. The two transverse magnitude curvatures sum to the positive transverse trace. PSD gives the exact compatibility inequality
 |P⊥∇div ξ|²≤(ξ·∇div ξ) tr(P⊥ Cρ)
by CS in the Cρ inner product and summing over e1,e2. For instance, if either axial or total transverse curvature vanishes, cross-curvatures linking those axes vanish too. These are geometric, full 3D constraints valid for every peak, even multiple or degenerate maxima.

At a.e. time of the actual maximum envelope, its growth law from e2edd8cf is thus
 (log M)' = ξ·Sξ − ν{ 2a²+(b+d)²/2 +(b−d)²/2 + c²+e²
                              + ξ·∇div ξ + tr(P⊥ Cρ) }.
The braces are a sum of genuine nonnegative contributions, with no energy reserve or added dissipation: this is exactly the original vorticity equation. It is an instantaneous necessary balance on a hypothetically concentrating core and remains valid at changes of active maximum (a.e.). Integrated with clock dτ=Mdt, each completed peak doubling requires log2 of net stretch despite all these signed interactions. At nonmaximal local points the curvature trace need not have this sign.

## What is and is not excluded
A peak can be locally flat and simultaneously have a locally constant vortex direction. The compact affine-core construction of e2edd8cf realizes this with positive initial stretch, so no universal strictly positive lower bound on the six losses at every instant follows from solenoidality. The missing dynamic claim is that the surrounding signed shell forcing and full Hessian cannot indefinitely rebuild axial stretching while keeping these transverse and longitudinal losses low (including migrating maxima). Do not assume it. In particular full pressure may reverse the future derivative without altering initial local jets.

Next: evolve the direction matrix and Cρ in the actual moving concentration neighborhood, retain pressure and mixed-viscosity terms in the α/transverse b equations, and search for a cumulative geometric incompatibility across completed peak doublings. ¾D₃ untouched.