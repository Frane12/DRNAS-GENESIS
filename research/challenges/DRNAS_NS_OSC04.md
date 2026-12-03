# NS-OSC-04: conditional energy-clock estimate and a scaling obstruction

For smooth unforced incompressible flow, E=||u||_2^2/2, Z=||grad u||_2^2/2, m=Z/E (where E>0), and E'=-2 nu Z. The identity from OSC-02 is m'=C-D with C=2<(A-m)v,J(u)v>, D=2 nu ||(A-m)v||^2. If m'<=K Z m for a finite constant K>=0 independent of future smoothness, integration gives m(t)<=m(0) exp(K E(0)/(2 nu)). This bounds H1 on the maximal smooth existence interval and implies continuation for smooth data. A signed cumulative bound suffices too: integral_0^t (m'/m) <= K integral_0^t Z, uniformly before the maximal time.

For nu=1, C=2<a,b>, D=2||a||^2. Since C-D <= C_+^2/(4D) (for D>0 by (C-2D)^2>=0 when C>=0; for C<0 the left side is negative), one can monitor a sufficient instantaneous coefficient C_+^2/(4D m Z). If D=0 then C=0. Sample maxima are not rigorous continuous bounds.

## Obstruction to a universal instantaneous coefficient depending only on E and nu

There exist smooth compactly supported solenoidal fields in R^3 with positive enstrophy production P=<Au,J(u)u>. To see this, take the periodic zero-mean OSC-02 initial field (positive P), express it as curl of a smooth periodic vector potential, and multiply the potential by a smooth cutoff equal to one on a large cube and zero outside a fixed-thickness enlarged cube. Taking the curl preserves solenoidality. The integral of -Delta u dot (-(u dot grad)u) equals P because Au is solenoidal; thus the interior contribution is positive proportional to volume, and the bounded boundary layer contribution is O(surface area). Large cubes yield P>0. A further fixed dilation fits the support in a torus chart.

Let w be such a compact field and set u_lambda(x)=lambda^(3/2) w(lambda(x-x0)), supported in a torus chart for sufficiently large lambda. The same volume-normalized convention is used throughout. Then E_lambda=E_w; m_lambda=lambda^2 m_w; Z_lambda=lambda^2 Z_w; the transfer C_lambda=lambda^(9/2) C_w, the dissipation D_lambda=lambda^4 D_w. Pressure projection does not alter the enstrophy transfer because Au is divergence-free. Therefore m'_lambda/(Z_lambda m_lambda)=(sqrt(lambda) C_w-D_w)/(Z_w m_w) grows without bound with fixed E and nu. This disproves an instantaneous K depending only on E and nu, not an initial-shape-dependent or time-integrated estimate. It is an initial-data obstruction, not a singularity or solution-trajectory construction. The script's rational scaling rows merely check the powers algebraically.

## Next target

A time-integrated bound using shape/phase cancellation independent of future regularity, or a verified finite-time bridge to an invariant small-data region for the specified periodic datum. Numerically separate spatial and temporal refinement for 4x amplitude; keep UNKNOWN for general regularity. Compare N48/H1024 vs N48/H2048 (time), N48/H2048 vs N64/H2048 (space), with N72/H4096 as further check. No assumption of universal negative feedback.
