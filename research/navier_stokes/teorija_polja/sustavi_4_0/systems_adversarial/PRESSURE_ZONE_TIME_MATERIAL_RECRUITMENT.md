# Physics first — temporal source/receiver balance and recruitment of the active core

Continuation of bb0fe90f and f6ecf142, same full optimized periodic 3DNS initial field, ν=.01. Actual diagnostic replay N80 and N80 Δt/2 to t=.012, no modification of the fluid evolution. Global regularity OPEN; no ¾D₃.

## 1. One pressure, all masks, exact signed attribution

Let q0=tr(A²)=|S|²−|ω|²/2, qK=−ΔpK=P_K q0+e be the actual native Poisson source. On nonzero retained modes let M_ij(k)=k_i k_j/|k|²−δ_ij/3 and M=0 otherwise. Its real self-adjoint action gives −H_dev=M(D)qK.

For any mask 0≤χ≤1 (binary or fractional), Eχ represents a receiver weighted by χ and E1−χ its complement. Same exact native pairing:

    ψχ=Σ_ij M_ij(D)(χ ω_i ω_j),
    Wdev(χ)=⟨qK ψχ⟩,
    Wdev(χ)+Wdev(1−χ)=Wdev(total).

Split source into χ 1_{q0≥0}q0, χ 1_{q0<0}q0, (1−χ)1_{q0≥0}q0, (1−χ)1_{q0<0}q0. Each contributes ⟨source ψreceiver⟩; append ⟨e ψreceiver⟩. The native mask remains inside M, and masks partition one fluid. Both receiver columns close with no unaccounted source. Full pressure in receiver χ also includes trace ∫χ qK |ω|²/3; its sign can differ from Wdev. All work reported below is a contribution to P′ or its integrated log(P) balance, not kinetic energy.

## 2. Compare instantaneous core and a transported label

Dynamic Eulerian mask χ_C=1_{|ω|≥.5 max|ω|}, recomputed from each actual accepted state. At t=0 also set χ_M=χ_C, then passively transport it with two conservative finite-volume tracer schemes, upwind and minmod. The velocity is the *actual* stage velocity of the unchanged Galerkin SSPRK3 fluid solver. No tracer backreaction, no threshold resetting.

For cell width h, use the normal face average of each spectral velocity component. For face normal i the Fourier multiplier equals exp(ik_i h/2) ∏_{l≠i}sinc(k_l h/2). Its backward-difference divergence is exactly the Fourier divergence ik·û times ∏_l sinc(k_l h/2), hence zero for the same solenoidal field. The tracer stages use exact same u, u+h_t f, and u+h_t(f+k2)/4 as the fluid SSPRK3, no velocity interpolation. Finite-volume flux differences preserve marker mass up to arithmetic. Minmod is a less diffusive control, not a certificate of exact material surfaces.

Two independent analyses were run: full source/receiver adjoint matrix at each step, and an independent direct physical Hessian contraction to distinguish overlap membership groups. At each node the four weights χ_Cχ_M, χ_C(1−χ_M), (1−χ_C)χ_M, (1−χ_C)(1−χ_M) sum to one. The second analysis separately evaluates local trace and deviatoric density on all four, not a modified NS simulation.

Numerical diffusion is explicitly retained: N80half at first record marker mass=.002076171875; normalized mixing ∫χ_M(1−χ_M)/∫χ_M is .60677 upwind, .38200 minmod. The marker is within [0,1] at all samples, mass error roundoff. Thus the results describe two numerical approximations to transported material membership, not exact particle identities. The stable qualitative pattern in both is stronger evidence than treating either numerical fractional weight as exact.

## 3. Entire time integral, all positive and negative returns

From sampled maximum relative margin (N80half t=.0005058001) to first recorded doubling (t=.0119377429), evaluate each signed W/P on each native time node and integrate trapezoidally; positive and negative pieces are split on the piecewise-linear interpolant. No missing intermediate fields, no interpolation of the actual fluid state. These integrals measure the existing pressure contribution to log(P), not an extra reserve.

| mask | dev core | dev outside | full pressure core (trace+dev) | full pressure outside |
|---|---:|---:|---:|---:|
| instantaneous core | +8.016279 | +.055952 | -2.128495 | +.544646 |
| transported upwind | +5.166494 | +2.905738 | -1.118154 | -.465696 |
| transported minmod | +5.843293 | +2.228938 | -1.226179 | -.357670 |

All rows total the same dev +8.072231210 and full pressure -1.583849297, consistent with the earlier native signed split. Dynamic outside dev is +.420122 positive, -.364170 negative; net positive +.055952. Therefore the *late negative instantaneous* outer dev is NOT equivalent to negative cumulative outside pressure. The full cumulative pressure brake resides in dynamic core, while outer total pressure is positive on this interval.

N80 base step control gives dynamic dev +8.001297/+ .051583 with positive outside +.416014 and negative -.364431. Different sampled maximum and first-record endpoints retained. Material upwind +5.150792/+2.902088; minmod +5.827663/+2.225217. The sign and separation are stable in both time controls; material scheme-dependent magnitudes differ.

Dynamic core source/receiver cumulative matrix, N80half (trace not counted here):

| local q0 source | to core | to outside |
|---|---:|---:|
| C,q0≥0 | -.001013484 | -.000866862 |
| C,q0<0 | +6.659586344 | -.299087341 |
| O,q0≥0 | +1.189833469 | +.261393516 |
| O,q0<0 | +.167872643 | +.094512925 |

Residual contributions ~1e-17 retained numerically. Core rotation-dominant source points give the majority of dynamic-core dev work (6.6596/8.0163=83.08%). Note that source q0 signs refer to local tr(A²), rather than signs of its projected qK; the Hessian remains nonlocal and indefinite. Thus not all positive return is from remote surrounding source points.

## 4. Actual chronological sign changes

N80half native sampled intervals:
- dynamic C,q0<0→O dev crosses from positive to negative [.00444631,.00448266];
- minimum of Y′ at .0061445649, still positive;
- total dynamic outside dev crosses from positive to negative [.00618047,.00621636];
- dynamic O,q0≥0→O crosses down [.00881211,.00884736].

N80 base step brackets [.00441131,.00448402], [.00614612,.00621793], [.00877869,.00884922], respectively; they overlap their half-step controls. No universal sequence claim. Outside of transported initial material label, dev remains positive in all sampled nodes in both tracer schemes. This is not a contradiction: the dynamic receiver includes fluid that was not initially marked.

At first record dynamic core volume grows from .207617% to .644727%, enstrophy share reaches 52.77%. The transported initial label retains .207617% mass, with only 14.35% or 16.71% of Z (upwind/minmod) in the same actual field. Approximately 78.9% or 93.6% of the numerical marker lies in the dynamic core; the rest is outside. The high-ω core is not an immutable set of fluid parcels.

## 5. Direct overlap accounting — recruitment is not just a label artifact

The independently reconstructed native physical trace and deviatoric Hessian density on four groups gives the following at same N80half first record (millions of native P′ units):

| minmod weighted group | volume % | Z share % | dev | full pressure |
|---|---:|---:|---:|---:|
| both | .194292 | 16.4572 | +31.6064 | -3.6594 |
| dynamic only (outside old label weight) | .450434 | 36.3132 | +40.2196 | -27.9010 |
| material only | .013325 | .2491 | -.0893 | -.1012 |
| neither | 99.34195 | 46.9806 | -12.0543 | +.1538 |

Thus at the record, unmarked weight within current dynamic core contributes 56.0% of its positive dev work in minmod, 65.7% in upwind. Over the whole relative-crest→record interval, its dev contribution is +2.201567 (minmod) or +2.874339 (upwind), while the overlap contributes +5.814712 or +5.141940. The two receiver memberships together reproduce the dynamic-core +8.016279. Since numerical marker diffusion is substantial, the precise percentages are not certified material values. Both methods agree that dynamic-core compensation extends substantially beyond the initially marked material, rather than being explained by the same frozen core.

At the minimum Y′, minmod overlap contributes +51.4305M and dynamic-only +16.7002M; at the record their contributions are +31.6064M and +40.2196M. The active receiver distribution changes dramatically while core total dev remains positive. This is an observed redistribution, not automatically a proof that a particular source region causes an event. Actual full pressure on dynamic-only group is negative at the record even though its deviatoric part is positive; do not identify deviatoric work with the entire pressure contraction.

## 6. Reproduction and verification

- N80 167 timestamps (166 matching original accepted times; final time clipped to .012); N80half 333 timestamps identical in Z,P,D,Y,t,tail to previous run. Independent evaluation of Y′ differs by at most 1.50e-7 absolute (rates millions). Native pressure replay vs previous full signed split differs by <=4.26e-6 absolute; dev <=7.06e-6.
- Maximum qK−P_Kq0 RMS 7.51e-11; per-column source matrix absolute closure <=3.24e-6. Terms 1e7–1e8. These are arithmetic checks for the finite grid, not a continuum certificate.
- Face-velocity max discrete divergence 1.13e-12; max stage outgoing CFL .193 (base), .097 (half).
- Independently direct overlap partition sums volume and Z to one within 9e-14; direct vs matrix receiver dev <=3.25e-6 absolute. Both material schemes conserve mass numerically, retain mixing and no clipping.
- Only temporal control here; previous four-grid snapshot comparison remains separate. No claim of converged sharp mask, converged material geometry, or sign from a universal PDE theorem.

Run with unchanged flow.hpp/pocketfft pinned in initial stress report:

    g++ -O3 -std=c++17 -pthread -I PATH_TO_JNI -I PATH_TO_POCKETFFT run.cpp -o run
    ./run n80 ../physics_singular_stress/initial.tsv 80 2 .01 .012
    ./run n80half ../physics_singular_stress/initial.tsv 80 4 .01 .012
    g++ -O3 -std=c++17 -pthread -I PATH_TO_JNI -I PATH_TO_POCKETFFT membership.cpp -o membership
    ./membership membership80half ../physics_singular_stress/initial.tsv 80 4 .01 .012
    python analyze.py
    python analyze_membership.py

Data stored as compressed base64 chunks, decode by concatenation and gzip. Create the target subdirectories first (mkdir -p n80 n80half membership80half); analyze.py supports both scratch and repository stress layouts. See data_manifest.json for exact chunk paths and SHA256 original CSV. New result: time-dependent region membership, same-pressure compensation and full pressure are distinct. Next mechanism discriminator is transport of source geometry through the same actual material path, including source/receiver cross-mask overlap, not another assumed global criterion.
