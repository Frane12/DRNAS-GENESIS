# Independent exact P4 origin I_b and high spectral viscous birth

Code exact_P4_origin_Ib_and_high_viscosity.js reconstructs the original initial 20 complex Fourier coefficients (from original_axial_highorder_h1_exact.py), full 92 generated nonlinear modes, 308 u_tt modes, all in BigInt common denominators. ν=1/1000, normalized periodic Fourier mean convention, not extreme ν=1e−8. No cutoff or source mode discarded.

Write L=-Δ, B(u,v)=-P[(u·∇)v], N=B(u,u), V=-νLu, u_t=N+V. N'_N=B(N,u)+B(u,N), N'_V=B(V,u)+B(u,V).
P=〈Lu,N〉; P'_N=〈LN,N〉+〈Lu,N'_N〉, P'_V=〈LV,N〉+〈Lu,N'_V〉. Y=P−νA=〈Lu,u_t〉. A′=2GA−2νB_moment, Y′=P'_N+P'_V−νA′ independently equals 〈Lu_t,u_t〉+〈Lu,u_tt〉 with u_tt=N'_N+N'_V−νLu_t. Energy-preserving nonlinear 〈u,N〉=0 exact; Y and Y′ exact independent equalities verified. Full pressure is included by Leray at every generated mode, not a separately allocated scalar budget.

Exact origin values:
U=99/16, Z=137/16, A=219/16, B_moment=401/16, P=1/2, GA=3, Y=7781/16000.
P'_N=114019/15360, P'_V=−3/1000, A′=47599/8000, Y′=355879781/48000000.
T_alpha=Y′−4Y²/Z=9605800493/1315200000>0.
alpha=Z Y′/(2Y²)=48755529997/363263766 ≈134.2152303.
chi=U Y/(νZ²)=770319/18769 ≈41.04209068; fixed diagnostic b=1, xi=(chi−1)/chi=751550/770319. d0=U²/(2ν²Z³)=78408000000/2571353.
I_b,s=xi d0 T_alpha=595587247242417375/2741054583941 ≈217283.979214; I_b,t=(2ν Z/U)I_b,s=144384787210283/240092372316≈601.3718213. The clock is s=log(U0/U), not the separate original enstrophy clock. This is the actual full initial active I_b source in fixed b=1 diagnostic. No unweighted modal energy channel is assigned to it.

High s3 audit separately: H=|k|>2 empty at t=0. u_H=t h+O(t²), h=P_H N(0) exact. ALL nonlinear high s3 source <Λ³u_H,Λ³N> = (16949/64)t+O(t²). Selected low mediator, middle input slope249/2 (from 41f5c6e98... exact rational audit), not total source. High s3 viscosity −ν||Λ⁴u_H||²=−(99757/64000)t²+O(t³), since ||Λ⁴h||²=99757/64; independent exact norm by integer Fourier sums. At t=0 total s3 viscosity on all occupied modes is −819/16000 (nonzero). If using derivative of full square instead of half energy, multiply both source and viscosity by 2; no comparing inconsistent normalization. High birth T(t)>0 sufficiently small follows from slope, not by itself a sign proof on full .01. The same 124.5 selected source does not establish a finite allocatable I_b budget.

Exact P4 origin only. To certify I_b actual sign/integral throughout (0,.01] requires reconstructing full polynomial-center Y′ (all pressure and mixed viscosity / full NS jets), true chi active mask, normalizing d0, and applying propagated continuum residual in norms sufficient for this nonlinear observable (including error in B moment / u_t or pressure contracted source), together with actual signed time integration. Prior punctured high s3 interval and all27 spectral certificates do not themselves give this mapping. None of the 2700 unweighted spectral entries is certified as direct individual I_b source; unknown is not physical zero.

Extreme .08865 separate actual three-lane full I_b audit52129056563 remains running. No conclusion across different viscosities, no continuum/R3 regularity claim. Reserve intact.
