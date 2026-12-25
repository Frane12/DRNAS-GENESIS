# Exact pressure-amplitude low coefficient bridge

Same degree6 exact center and original periodic seed; q=tr(∇u)^2=-div N, raw N=-u·∇u, pressure Hessian tracefree K⁰. All actual generated Fourier modes included (q counts 80,246,628,1184,2048,3172,4716,6472,8864). Low exact coefficients n=0..8 of Qp=||q||₂² and W=||K⁰||₂²=(2/3)Qp. The latter is full exact Frobenius Fourier isometry. Qp center derivative coefficients n0..7, and actual NS vector-field directional derivative at state v(t) corrected exactly through n7 by DQp(v)r, zero through n5. The residual corrections n6,n7 computed all modes as 2<q,Dq(v)r> with Dq(v)r=−div(N(v,r)+N(r,v)). No equality between v and actual solution assumed. Center Qp0=2963/128, derivative−6579611/408000; W0=2963/192, derivative−6579611/612000. Thus pressure amplitude initially decays, not just anisotropic weighted contraction. Need rigorous interval and normalized geometry error before sustained sign assertion; quartic positive coefficient majorant A1⁴ bounds actual finite high-time tail.

For γ=−Π/(Z√W), exact derivative wherever W,Z>0:
 γ′=−Π′/(Z√W)+ΠZ′/(Z²√W)+ΠW′/(2ZW^(3/2)).
No pure angle interpretation: normalized amplitude and enstrophy-weighted anisotropy still include spatial coupling. Signed pressure and geometric direction must be audited separately. This low polynomial is not R³ uniform proof. Source and correction in event_pressure_amplitude_center.py.
Action https://github.com/Frane12/DRNAS-GENESIS/actions/runs/51823221036.
