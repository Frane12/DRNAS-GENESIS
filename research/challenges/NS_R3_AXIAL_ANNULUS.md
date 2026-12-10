# Axial height, circulation and the cost of cancellation

Take a smooth unforced incompressible 3D Navier–Stokes solution on a regular prefix in the whole space, with sufficiently decaying finite-energy data and viscosity ν>0. Energy per unit density is E(t)=½∫|u|². Use full circle circulation Γ(ρ,z)=∮u·dl, which equals 2π times the reduced circulation in AXIAL-HEIGHT04. At one instant choose any straight axis, axial interval I of length h>0 and radii 0<r<R. All circles are coaxial at this instant. The choices may vary measurably with time because nothing below differentiates them. Let A denote the resulting cylindrical annulus, E_A=½∫_A|u|², J_A=∫_A|ω·e|² and g(ρ)=‖Γ(ρ,·)‖ in L²(I).

## Energy on a range of circles

Cauchy–Schwarz around one circle gives Γ²≤2πρ∮|u|² dl. Integration in z and dρ/ρ gives

    ∫_r^R g(ρ)² dρ/ρ ≤ 4π E_A.

Equality occurs for a purely tangential, angle-independent field in the annulus. If g(ρ)²≥hγ² for every intervening radius (almost every suffices), E_A≥hγ² log(R/r)/(4π). Thus at any such instant

    r ≥ R exp[−4π E(t)/(hγ²)].

This gives a uniform positive floor along the trajectory if R, h and γ have positive uniform lower bounds since E(t)≤E(0). A lower bound on just the innermost circle is insufficient. A version with intermittent radial coherence replaces log(R/r) by the logarithmic measure of the radii where the lower bound holds. No axial symmetry, fixed parabolic shrinking rate or material circulation conservation was used.

## If the circulation decreases outside the core

There is a radius ρ∗ in [r,R] with g(ρ∗)≤b, where b²=4πE_A/log(R/r). Stokes on the planar annulus at each z and Cauchy–Schwarz give
‖Γ(r,·)−Γ(ρ∗,·)‖² ≤ π(ρ∗²−r²)J_A. The reverse triangle inequality yields

    J_A ≥ (g(r)−b)_+² / [π(R²−r²)].

It costs axial vorticity in the surrounding fluid to cancel a large inner circulation using little annular kinetic energy. For measurable moving cylinders, ν∫J_A dt≤E(s) on a smooth interval starting at s, by ∫|ω|²=∫|∇u|² and the unforced energy balance. This is a space–time upper budget for the lower bound above, including its positive part. It does not identify local viscous energy loss with νJ_A. For simultaneous cylinders, only sum costs on disjoint annuli or account for multiplicity.

## Full-equation check and the remaining dynamical step

The smooth-data example in NS_R3_Z_COLLAPSE02.md gives, at the initial strict global vorticity maximum, M′/M=ν/h_z² and h_z′=−5ν/h_z. Here h_z is the curvature width of log|ω| along the axis. It is distinct from the active interval length h and from the length of a material segment. The example is an actual local time derivative for the full equations. It rules out unavoidable immediate weakening from small axial width, not eventual weakening along that solution.

Under u_λ(x,t)=λu(λx,λ²t), lengths and energy scale as λ⁻¹, full circulation and log(R/r) are invariant, and J_A scales as λ. This produces arbitrarily small smooth vortices across different data. If R/r stays bounded and h is of order r, the lower energy cost tends to zero for fixed γ. A shrinking active height, cancellation by neighbouring cores, or migration can all defeat the radius-floor hypotheses. None constructs a singular solution. To close a proof one would need to show, on the same trajectory, that all potentially singular concentrations incur a divergent cost or meet an independently proved continuation criterion. Opposite circulation can also cancel around a fixed axis while vorticity remains large. A continuum audit of the new conditional bounds remains open.

Coordination: compare AXIAL-HEIGHT01–07 (#262–268), Z-COLLAPSE (#272–274), pressure (#269, #289), phase (#290) and high-frequency feeding (#294) in the existing joint research record #291. Finite controls concern the inequalities and the scope of the inferences.
