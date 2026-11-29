# NS-GRAV-14 — one material-pair growth/decay episode

Numerical research only; no new CORE certificate type. Local calculations ran outside the installed DRNAS runtime. The existing NS-GRAV-13 identities are used as diagnostics. Unforced incompressible periodic Taylor–Green flow on [0,2pi]^3, nu=.01, dealiased Fourier RK4. Same 64 material tracer pairs on N32 dt=.04 and N48 dt=.025 to t=10; N64 dt=.02 to t=5. Initial separation .4; random seed 1401. Cubic periodic interpolation at RK4 stages. Material tracers are not individually tracked vortex tubes; viscosity can change the vortex lines through them.

Sampled global enstrophy maxima at t=4.8 are .6471712190, .6485314654, .6485733406 on the three grids. Initial Z=.375, N48 Z(10)=.2640955108.

Exploratory post-run selection: zero of 64 pairs satisfied a 25% growth threshold on both N32,N48 together with peak-time agreement within .4, peak-amplitude agreement within 10%, peak in [.6,8] and final W/peak<=.6. Lowering rise threshold to 15% identifies zero-based indices 15,18,29,32,33. Three of these (29,32,33) have the geometry indicator G=tan(theta/2)/sqrt(r) at peak <=.8 of initial and a negative pressure contribution to alpha derivative at peak on both grids. Selected lowest index 29, human label 30; index 18 illustrates increasing G despite eventual decay. Counts are correlated diagnostic samples, not population inference.

Selected pair N64: W(0)=1.05941, sampled peak W(2.8)=1.29541, W(5)=.84293. N48 peak W(3)=1.29448185, N32 peak W(3)=1.36771459. Angle from 32.04 to 22.11 degrees by N64 peak, r=.4 to .74731, G=.45396 to .22604. Pressure term -xi^T Hess(p) xi changes from positive to negative around t=1.4; negative at peak (-.12262) and positive again at t=5 (+.18560). This term changes the stretching rate, not vorticity directly. It is one of several terms, not proof of causal sufficiency. On N64 [2.8,5], integrated alpha=-.228062 and viscous log-amplitude contribution=-.204519; sum=-.432581 vs measured log(W(5)/W(2.8))=-.429705 (residual +.002876). N32 larger residuals; late trajectory values are not grid-converged, and N64 was not run to t=10. No rigorous discretization bounds.

Reproduce from this directory:
```sh
python cycle_model.py 32 .04 10
python cycle_model.py 48 .025 10
python cycle_model.py 64 .02 5
```

A complete observed growth/decay episode is not a periodic orbit and not a global regularity proof. Next: independently sample additional initial conditions and derive a uniform signed control on the pressure/geometry feedback. No novelty or empirical validation claim. Full DRNAS NHC verification of this new cycle is not available.
