# NS-GRAV-04 — common geometry of collapse, sink analogy and vortex-core barrier

The sink is a physical analogy, not a solved model of a real free-surface drain. In an approximately axisymmetric inviscid exterior with no torque, r*u_theta is constant along a parcel. A contracting material circle spins faster, but a potential vortex u_theta=C/r has zero ordinary vorticity away from the axis. Do not equate angular velocity with curl.

For a smooth material map F, dot F=A F, A=grad u, J=det F, and rho=rho0/J. In inviscid barotropic flow with conservative body acceleration, omega=F*omega0/J (Cauchy invariant). Incompressible J=1 does not bound the singular values of F. Viscosity adds a transported diffusion contribution, so the inviscid Cauchy formula alone does not apply.

## Exact viscous model

For an axisymmetric Gaussian/Burgers vortex with externally imposed strain u_r=-alpha(t)*r/2, u_z=alpha(t)*z, kinematic viscosity nu>0, and circulation Gamma, put y=ell^2>0 and
omega_z=Gamma/(pi*y)*exp(-r^2/y).

The axial vorticity equation has residual
Gamma*(r^2-y)*exp(-r^2/y)/(pi*y^3) * (y'+alpha*y-4*nu).
Hence y'=4*nu-alpha*y is sufficient. For constant alpha>0, y*=4*nu/alpha and y(t)=y*+(y0-y*)exp(-alpha*t). More generally, if alpha(t)<=M for constant M>0, comparison implies y(t)>=min(y0,4*nu/M). If the positive part of alpha is time-integrable on a finite interval, y(t)>=y0*exp(-integral max(alpha,0)).

The missing bound is a self-consistent estimate of strain in the full unforced finite-energy 3D NS system. The Burgers model uses an imposed strain field and is not a global finite-energy R^3 flow.

## Counterexample to a naive viscosity-only barrier

For imposed alpha=p/(1-t), p>0, 0<=t<1, the exact positive width is
y=y0*(1-t)^p+4*nu*((1-t)^p-(1-t))/(1-p) for p!=1,
or y=(1-t)*(y0-4*nu*log(1-t)) for p=1.
The limit y->0 at t=1 holds despite positive viscosity. The exact residual and limit were tested at p=1/2,1,2. This is not a counterexample to the Clay problem because the singular straining field is imposed and is not a finite-energy admissible initial-value experiment.

For p=2, normalized 4*nu=1 and u=1/(1-t), the polynomial system is u'=u^2, y'=1-2uy. Exact local Lie-kernel search of nine nonconstant monomials to degree three yielded rank 8, kernel dimension 1 and invariant I=u^2*y-u. It gives y=(1-t)+(y0-1)*(1-t)^2. This invariant is NOT provided to the existing GENESIS discovery input.

The separate spherical dust model has a=(1-t)^(2/3), H=-2/[3(1-t)], R=2/[9(1-t)^2] and contraction s=-H obeys s'=3*s^2/2 on that solution. The common mechanism is positive quadratic feedback of contraction or strain, not equivalence between the complete physical models.

## Run

```sh
python3 drnas.py --file research/ns_gravity/geometry_portfolio.json --seconds 150
python3 research/ns_gravity/audit_geometry.py
```

The portfolio uses existing CORE/GENESIS discovery and NHC scope. The local reference was actually evaluated with SymPy in the chat environment; the full integrated runtime was not executed. No new PDE proof, physical validation, or scientific novelty is asserted.

References: P. A. Davidson, Turbulence in Rotating, Stratified and Electrically Conducting Fluids, section 2.4 (Burgers vortex); University of Cambridge Mathematical Tripos Part III, 2012, paper 73, problem 1(i), https://www.maths.cam.ac.uk/postgrad/part-iii/files/pastpapers/2012/paper_73.pdf .
