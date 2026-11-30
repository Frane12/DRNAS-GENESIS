# IRS-28. Finite-time control at vorticity maxima

Run the unchanged four-mode input with the integrated controller.

```sh
python drnas.py --file research/challenges/DRNAS_IRS28_FINITE_PREFIX.json --seconds 120
```

With a sufficient global estimate, the signed route uses its existing NHC verifier.
When that search is inconclusive, the optional finite-time calculation records the
time reached and the bound described below. The controller reconstructs the
reference and checks every supplied time step before returning the finite record.
The global verdict remains UNKNOWN. Finite reports sit outside global proof memory.

## Measured coverage

At the same 120-second budget per input, through the public controller:

| Initial amplitudes | Replayed endpoint | Checked steps | Upper bound on the signed integral |
| --- | ---: | ---: | ---: |
| A=128, B=1 | 32997/8388608 | 199 | < 3.199 |
| A=32, B=16 | 64507/8388608 | 191 | < 3.842 |

The planar A=128, B=0 control returned its registered planar reduction.
The prior signed route stopped on its first interval on both 3D inputs. The
existing H¹ renewal route separately reached 1/256 on the hard input and
35/4096 on the pilot, under a 65-second budget. Its error norm and reported
quantities differ. The weighted H³ run returns an explicit bound at the
vorticity maxima for both inputs. In each case the dyadic step ultimately
dropped below the search floor, and the global verdict was UNKNOWN.

## Comparison estimate

In the normalized variables τ=νt and U=u/ν, use the degree-six Taylor reference V
with up to 32 positive Fourier vectors per phase and coefficient. Its constant term
is the exact initial field. The residual F uses the complete convolution, including
the modes omitted when constructing V. For the error e=U−V set

    w(k)=(1+|k|/K)³, K=8, X=||w(D)e||₂.

Norms use the spatial average on the 2π-periodic torus. Let C² bound
Σ |k|²/w(k)². Cauchy–Schwarz gives Σ|k||ê_k|≤CX. On the integer shell
||k||∞=n there are 24n²+2 points. Each summand is bounded by the smaller of
3n²/(1+n/K)⁶ and K⁶/n⁴. Beyond n=64 use the latter and the integral test.

Write B(v,u) for projected advection and take the weighted L² energy estimate.
The leading transport by a solenoidal field has zero real inner product. The
Leray projector commutes with w(D), and viscosity contributes a nonpositive
term. The result, in the upper-derivative sense at X=0, is

    X′ ≤ f(τ) + L(τ) X + 7 C X².

Here f bounds ||w(D)F||₂. For every temporal monomial of F use Parseval across
all Fourier vectors and both phases. Apply the triangle inequality across
temporal powers. For a real or imaginary reference coefficient v at frequency
p with r=|p|, the multiplier in L is

    |v| [ 2r + (21/4)r²/K + (9/2)r³/K² + (11/8)r⁴/K³ ].

To see this, in the commutator from B(V,e) set z=q+sp for 0≤s≤1.
Solenoidality implies v·q=v·z and |(v·z)(p·z)|≤|v|r|z|²/2.
Differentiate w(z) along the segment. Dividing by w(q) gives the bound
(3r/2)|v|∫₀¹(1+sr/K)³ ds. In B(e,V), the principal strain costs
r|v|/2 because the symmetric rank-two tensor formed by transverse p and v has
operator norm r|v|/2. The commutator costs at most
r|v|[(1+r/K)³−1]. Young's Fourier convolution inequality gives the stated L.

For B(e,e) subtract transport again. With p and q now denoting lengths, the
absolute commutator symbol times q is bounded by

    3p w(q) + 3p² q(K+q)/K³ + p³ q/K³.

Twice the middle monomial p²q(K+q) is bounded by p(K+q)³+p³q.
Bound the convolution endpoints in ℓ¹×ℓ² and ℓ²×ℓ¹. Their coefficients
sum to seven. This explains the 7CX² term without estimating an unweighted
derivative of the error from sample points.

## How each accepted interval is checked

The envelopes have nonnegative rational coefficients. On [a,b] bound them
by their values at b. Given incoming error x and a proposed outgoing upper
bound y≥x, replay checks

    y − x ≥ (b−a)[ f(b) + L(b)y + 7Cy² ].

The line from x to y is then a supersolution on the whole interval. The search
uses the smaller quadratic root and dyadic subdivision. Replay checks the
inequality directly. Each interval inherits the preceding endpoint bound, and
the first one starts at zero. Bounded X controls H³; the smooth periodic
solution continues over this finite prefix. Above and below square-root
rounding use integer arithmetic. Fractional time coordinates are normalized,
and the physical endpoint is reported separately.

## Quantity controlled at vorticity maxima

Let q=|ω|²/2, let S be strain, and average S over a ball of radius R=π/8 to
form S_far. Define S_near=S−S_far. For M=max q>0 take the maximum of
(ω·S_near ω + νω·Δω)/q over **all** points attaining M, and call it a_R.
At each such point ω·Δω=Δq−|∇ω|²≤0. The near-field multiplier has absolute
value at most min(2,|k|²R²/10), from the ball average of 1−cos(k·x).
Using π<22/7, the reference contribution is bounded by a polynomial H whose
coefficient contribution per mode is 2 min(2, |k|²(22/7)²/640)|k||v|.
The error contributes at most 4CX. On a checked interval the integral of a_R
increases by at most (b−a)[H(b)+4Cy]. The cumulative upper bound also covers
each earlier partial interval because this upper envelope is nonnegative.
Normalization leaves the time integral invariant.

This ceiling controls possible positive accumulation. Its sign does not
establish damping. Extending through [0.139,0.150], and validating the late
Fourier smallness criterion at t=4, require longer continuous estimates.

## Analytic sign check on the starting field

For the supplied family with positive A and B, all initial maxima of q are
(0,π,π) and (π,π,0) modulo 2π. This follows by saturating the simultaneous
componentwise bounds on ω, namely A, 2A+B and A. At both points
q₀=(2A²+(2A+B)²)/2. Write g₁ and g₂ for the ball-average multipliers at
|k|²=1 and 2. Direct differentiation of the four sine modes shows that
the initial value of a_R at ν=1 is

    [A³(2−3g₁+g₂) − A²B(1−g₂) − (9A²+5AB+B²)] / q₀.

The final parenthesis is minus ω·Δω. To reproduce a sign enclosure using
rationals, take l=(333/848)² and h=(22/56)², which enclose R².
For m=1,2 use 1−mh/10 ≤ g_m ≤ 1−ml/10+(mh)²/280. These follow by averaging
the second- and fourth-degree Taylor bounds on cosine over the ball.
The expression decreases in g₁ and increases in g₂.

| A, B | Rationally enclosed initial value (rounded outwards) |
| --- | ---: |
| 128, 1 | [−2.366, −2.336] |
| 32, 16 | [−2.851, −2.844] |
| 1024, 1 | [2.154, 2.380] |

For the hard datum both maxima have strictly negative values. Smooth local
existence and compactness imply negativity persists for some positive time:
any sequence of maximizers at times decreasing to zero has subsequential
limits among the two initial maximizing points. This argument gives no
quantitative negative-sign duration. The replayed quantitative bound above
allows both signs during its full interval.
