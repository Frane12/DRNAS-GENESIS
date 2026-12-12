# PACKET-MIN25 — signed rates of geometric feeding efficiency

For smooth unforced solenoidal Navier–Stokes on a periodic domain or decaying R3, let h=P_tail u and l=u-h, with orthogonal Fourier projections commuting with Leray and derivatives. Define F=-P_tail P_Leray[(l dot grad)l], Q=-P_tail P_Leray[(h dot grad)l], r=||h||, f=||F||, q=||Q||, D=nu||grad h||², H=d||h||²/(2dt). By MIN24,
H=<h,F>+<h,Q>-D.
On intervals of nonzero norms define c_F=<h,F>/(rf) and c_Q=<h,Q>/(rq). Then
H=rf c_F+rq c_Q-D.
Differentiating exactly gives H'=A+G, where A=(rf)' c_F+(rq)' c_Q-D' and G=rf c_F'+rq c_Q'. At zeros use the unnormalized derivative of work; normalized coordinates are not defined there. All derivatives come from the full NS tangent u_t=N-nu|k|²u, F'=-P_tail P_Leray[(l_t dot grad)l+(l dot grad)l_t], Q'=-P_tail P_Leray[(h_t dot grad)l+(h dot grad)l_t]. D'=2nu<grad h,grad h_t>. Compare to independent derivative of <h,N>-D, and centered directional differences along the full tangent.

A useful sufficient condition: if H(t0)<0 and A+G<=L on a whole interval, with L>0, no upward zero is possible before t0-H(t0)/L. In particular if A<=a and G<=-g throughout and g>=a, no renewal occurs there. If g<a, use L=a-g. This is conditional; observed values do not prove future interval suprema or infima. If C=r(f+q)>0, eta=J/C and eta_critical=D/C, H=C(eta-eta_critical); renewal is governed by both a moving threshold and signed work alignment, not monotonicity of either cosine. C may be zero. No claim that H<0 is invariant or that G<=0 universally.

For either normalized channel x=h/r, y=F/f (or Q/q), c=<x,y>, exact c'=<x',y>+<x,y'>. In real Hilbert space, for c>-1 the shortest-geodesic parallel transport P_{y->x} z=z-<z,x>(x+y)/(1+c) on the unit sphere gives
|c'| <= sqrt(1-c²) ||x'-P_{y->x} y'||.
Indeed c'=<x'-P y', y-cx>; the tangent transport identity follows by direct expansion. The fallback sqrt(1-c²)(||x'||+||y'||) handles antipodal degeneracy, and at alignment c'=0 by tangency. This inequality constrains instantaneous relative rotation, not its sign. No assumed universal decoherence.

Diagnostic counts: nondegenerate cases with G<0; A>0 but A+G<0 (geometry overwhelms positive amplitude/viscous rate); H<0 but G>0 (recoherence risk); H>0 but G<0; actual sampled zero-crossing brackets in both directions. Counts are correlated along trajectories and across nested tails. No interval certification; high resolution N96 uses snapshots only. Include heat control, distinct random seeds, optimized stress, matched temporal refinement and resolution comparison. No native Core run; no main merge; arbitrary R3 regularity UNKNOWN.
