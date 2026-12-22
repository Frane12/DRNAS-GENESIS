# ENERGY16 / GEOMETRIC17 archival replay

No DNS, no CI workflow and no extrapolation to regularity. Existing artifacts are identified by Actions run + artifact IDs and SHA-256 in manifest.json; CRC is checked before extracting streams. The extreme96 artifact is a completed prefix through t=2.6648 of a canceled workflow, whereas extreme64 reaches t=3; do not compare their whole-window doses as matched. REFINE96 retains the Galerkin scalar trajectory, not full untruncated temporal evolution. Its archived CSV has neither E nor global B′, so measured ΔE and derivative channels are blank there, with clock-predicted ΔE separately identified. No private artifact URLs are saved.

```sh
python3 replay.py --manifest manifest.json --out result --zip tg48=/path/to/tg48.zip --zip tg64=/path/to/tg64.zip
```

Native stream conventions: Z=〈|ω|²〉/2, B=P_csv vortex production, D=D_csv=νP_pal. CSV B/Q/F/G are differently named native diagnostics and are not the B/Q/G defined here. Native H=(B−D)/(2Z²) is checked arithmetically; integral residuals independently compare Z′=B−D and E′=−2νZ. G_geo=B_+⁴/(Z² P_pal³), Q=[B−D]_+/Z² and y=D/B when B>0. The phase identity Q=G_geo y³(1−y)_+/ν³ is checked at every sample; source decomposition is only logged where the logarithm exists. In native archives the pressure/stretch/viscosity terms enter 4B′/B; the gradient-stretch/transport/viscosity terms enter −3D′/D; unassigned residual is separate. Do not equate the sum with a continuum certificate.

The integrated Q²Z dose clips linearly interpolated sign crossings; G doses use trapezoids. Peak times are saved samples, terminal maxima flagged. At each first hit of 2ⁿ Z₀, report independently interpolated measured and energy-clock ΔE when both exist, and log(2)/Δτ. The distinct frontier estimate approximates d(log Z)/dτ on positive sampled record legs; it is not a continuous bound. No fitted parameters, early peaks do not show causal braking, and neither this analysis nor the analytic note claims global regularity. See ANALYTIC.md.

Archived comparison: TG 48³→64³ and random17 48³→64³ are matched at ν=.01, T=1.6 and dt=.0025. The 96³ REFINE result remains underresolved; LAW14 is not triggered. WAVE64/96 use same ν, amplitude and timestep; 96³'s shorter horizon prevents whole-run comparison. NO new temporal resolution claim is made by this archive-only replay.

In all nine traces B is positive at every saved sample between the early G peak and the later sampled B peak. The separate log-endpoint decomposition finds that the palinstrophy denominator alone outweighs production growth in those windows. This is endpoint accounting, not monotonicity between samples. No compatible fourth vorticity moment M was found, so A/I decomposition is not evaluated. REFINE R=.5 is a global high-pass strain channel, not a local spatial core.
