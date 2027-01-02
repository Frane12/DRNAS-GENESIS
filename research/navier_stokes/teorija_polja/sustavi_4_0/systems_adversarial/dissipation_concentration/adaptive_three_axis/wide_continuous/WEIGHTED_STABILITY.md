# Wide exact convolution and weighted stability, K5
Scope: finite dyadic 3D periodic Fourier polynomials, unforced NS, ν=1/10000. No global proof on R³, no consumption of ¾D₃.

## 128-bit reconstruction
The previous signed-64-bit output range was reached at B=33 even though CRT
had ample modulus. Keep input signed-64-bit (bounded), use signed-128-bit
CRT outputs with explicit little endian low/high uint64 limbs. A signed
value is low + (high - 2^64 if high >= 2^63 else high)*2^64. Python uses
arbitrary integers. Input header and exact byte length, reality, divergence,
mean, CRT uniqueness condition, support and exact energy polynomial are
checked. Three validated NTT primes suffice on the present B=36 dataset;
two primes fail safely. This does not cover unbounded input or arbitrary B.

## Weighted H³ estimate
On the mean-zero torus define w(k)=(lambda^6+|k|^6)^(1/2), lambda>=1,
Y=||w(D)(u-v)||₂. In particular ||u-v||_{Hdot³}<=Y.
Let a_p=|p|, q denote error frequency, p trial frequency.
The scalar reverse triangle inequality gives
|w(p+q)-w(q)| <= ||p+q|³-|q|³|
 <= 3a_p |q|²+3a_p²|q|+a_p³.
For j=0,1,2,3, |q|^j/w(q)<=lambda^(j-3).
For the linear term v·grad e, the exact divergence-free transport
cancellation leaves only the Fourier commutator. Its coefficient bound
after including |q|/w(q) is
3a_p + 3a_p²/lambda + a_p³/lambda².
For e·grad v, use w(p+q)/w(q) <= 1+3a_p/lambda+
3a_p²/lambda²+a_p³/lambda³. Young's convolution inequality and
the orthogonal Leray projection yield the sum
A_lambda = sum_p |vhat(p)| [4a_p + 6a_p²/lambda
                            + 4a_p³/lambda² + a_p⁴/lambda³].
For the quadratic error term use exact L² cancellation and the previous
homogeneous H³ commutator estimate (70 ||e||_{Hdot³}³ for the weighted
energy inner product, see scaled_strict/SCALED_STRICT_VERIFIER.md).
The weighted norm is exactly the sum of those two squared norms; hence
that inner product divided by Y is bounded by 70Y². Viscosity is
nonpositive in both norms. With r=v_t+P(v·grad v)-nu Delta v:
 Y' <= A_lambda Y + 70Y² + ||w(D)r||₂.
At Y=0 use the upper Dini derivative. No additional dissipation counted.

On each slab, coefficients of the temporal polynomial give an exact
upper bound for sup A_lambda using triangle inequality and rounded-up
square roots and positive rational weights. R<=sqrt(h int ||w(D)r||²)
is computed with exact Fourier residual including all modes to 2K.
Directed residual quadrature uses the exact degree-12 polynomial
integral, with outward rounding to 2^-100. The previous Riccati
comparison is then applied in this same weighted norm, not changing
norm or resetting error between slabs. All decisions rational.
The displayed bound proves actual Hdot3 error <= Y; its failure against
a tolerance is not proof actual error exceeds it.

## Reproduction
Use original opt09.npz (SHA256 f8bf231fd1b631e36d802d90665af2381d60d52ba03dc5b88d4969dff90e1181).
g++ -O3 -march=native -fopenmp ntt3_cert.cpp -o ntt3_cert
python prepare_k5.py 15 36 1/1000 8
./ntt3_cert 15 4 4 file wide36.bin 0 k5_input.bin
python residual_interval.py wide36.bin 1/10000 1/1000 \
  "$(python -c 'import json;print(json.load(open("k5_input.json"))["initial_xminus1_error_upper"])')" \
  "$(python -c 'import json;print(json.load(open("k5_input.json"))["initial_W_error_upper"])')" 8
python chain_weighted.py
The weighted field of residual output is the valid weighted certificate
input; legacy H3/Xminus1 outputs are ancillary, and the initial y0 used
is the larger weighted error. File format is not interchangeable with
the old signed64 version. Each continuation polynomial starts at the
exact integer sum of the previous polynomial coefficients. SHA256
start/end checks are stored; each previous accumulated error is rounded
up and inherited.

## Status
PASS: rational finite-polynomial convolution and weighted comparison.
GLOBAL REGULARITY OPEN: no automatic termination guarantee, no certificate
for arbitrary infinite initial spectrum; no claim about a true singularity.

## Whole-space continuum bridge (separate theorem)
Use the unitary Fourier transform on R³, so convolution in the product
has factor c0=(2pi)^(-3/2). Define W_lambda on L²(R³) by the same
frequency weight sqrt(lambda^6+|k|^6). The linear proof above applies
word for word with A_lambda = c0 * integral |vhat(p)| [4|p|+
6|p|²/lambda+4|p|³/lambda²+|p|⁴/lambda³] dp.
No zero-mean hypothesis is needed in this inhomogeneous norm.

For the nonlinear error use
 c0 integral |k| |ehat(k)| dk
 <= Y [c0² integral |k|²/(lambda^6+|k|^6) dk]^(1/2)
 = Y / sqrt(6 pi lambda).
Indeed the radial integral is 4pi/lambda * int_0^infty x^4/(1+x^6) dx
=4pi²/(3lambda). With the same cubic commutator bound and divergence-free
L² cancellation, the nonlinear weighted energy contribution is at most
10 Y³/sqrt(6 pi lambda). Divide by Y:
 Y' <= A_lambda Y + (10/sqrt(6 pi lambda)) Y² + ||w(D)r||₂.
This is a finite-prefix a posteriori continuation inequality for the
actual full continuum problem under finite input/error/residual bounds.
It does not prove that the bounds can always be maintained.

continuous_box.py exercises the actual R³ convolution, without NTT or
sampling, for vhat(k)=i eps (k cross (1,2,3)) on [-1,1]^3, zero outside.
This real solenoidal finite-energy field lies in every H^s and has all
three velocity components. The Fourier discontinuity at the cube boundary
does not obstruct spatial smoothness. The constant-in-time trial has
exact input error zero. Its nonlinear Fourier convolution is evaluated
by polynomial integration over the intersection of two cubes on each
of eight output octants of [-2,2]^3. All integrals of the unprojected
weighted squared magnitude are exact rationals. The Leray projection
is included via contraction (a rigorous upper bound, not a purported
pointwise projected computation). The viscous term is integrated
exactly over the input cube. Fourier normalization is bounded using
(2pi)^(-3/2)<1/12. For lambda=8 the nonlinear coefficient is <1.
The residual covers the entire spatial continuum, and the same rational
Riccati comparison gives an exact interval bound for the true solution.
This is a simple analytic stress control, not a whole-space K5 replay.

## Adaptive proof norm: preserve the independent L² history
For the error e=u-v the L² energy equation has exact cancellation of
(v+e)·grad e, the pressure projection and the quadratic error transport.
Only the symmetric part of grad v can contribute to e·grad v. Thus
  d||e||₂/dt <= ||S(v)||_infty ||e||₂ + ||r||₂.
The original A_lambda/4 is a safe upper bound of ||grad v||_infty.
The accepted 13-step history has a separate L² envelope, using the same
residual-sector sums integrated once, not a second physical energy budget.
It gives L² error <= 5.6223431e-7 at t=.013, while W8 <= .068960244.
At a proof norm change,
 W_new² = W_old² + (lambda_new^6-lambda_old^6)||e||₂²,
so the old error is not reset or guessed. At lambda_new>=lambda_old, the
two independent inherited bounds give a rigorous new upper bound.

Further sharpen the linear e·grad v work: split
 w(D)((e·grad)v) = ((w(D)e)·grad)v + [w(D),(grad v)]e.
In the energy inner product the first term uses only S(v). Each solenoidal
Fourier coefficient of S has Frobenius norm |p||vhat(p)|/sqrt(2), by
p·vhat(p)=0 (also for complex vhat). Bound 1/sqrt(2) <= 3/4.
The second term costs only the difference of the weights, so it
contributes 3|p|²/lambda+3|p|³/lambda²+|p|⁴/lambda³.
Together with the transport commutator the coefficient becomes
 (15/4)|p|+6|p|²/lambda+4|p|³/lambda²+|p|⁴/lambda³.
This is a signed-strain cancellation before the norm estimate, not
an assumption that strain is negative. It applies also in R³ with
the same Fourier normalization.

The 14th exact trial (same coefficients, same inherited 13th endpoint,
same tolerance 0.1) is rejected with W8. A half-step with W8 succeeds
to .0135 but the next half-step still fails. Switching to W24 with the
old linear bound gives .1010463 (still not certified). Keeping the
signed strain split and searching integer lambda 8..48 by *exact
rational* upper bounds gives lambda=26 and .099122248 < .1 on the
original full 14th trial. Thus t=.014 is certified, 23.33 times the
old .0006 chain. The bound is in W26 and implies Hdot³ error <= .1.
No resetting, re-quantization of start, or changing the computed field.

The search uses H3_residual_sq_upper + lambda^6 times the sum of L²
sector upper enclosures from the same exact residual; no recomputation
of the PDE to select a proof weight. Each bound is independently
sufficient, so searching among them does not weaken certification.
The proof norm has sharply reduced overestimation, not demonstrated
infinite termination. The next interval at tolerance .1 remains OPEN.

Additional reproduction after the original chain stops:
```sh
cp ntt3_cert ntt3_cert_checked
python audit_wide.py
python replay_chain.py
python half_refine.py
python norm_switch.py
cp w14.bin w14_32.bin
python norm_switch32.py
python signed_norm_search.py
python continuous_box.py
```
The continuous control additionally checks zero divergence and exactly zero
nonlinear energy by rational Fourier-box integration. Its certified
interval h=.001 has W8 error <=2.527526714e-6.

The weighted 14-step result is a periodic K5 result, the continuous
control is separate whole-space data. Both concern full PDE residual
enclosures of explicit trial functions, not a proof of global regularity.
