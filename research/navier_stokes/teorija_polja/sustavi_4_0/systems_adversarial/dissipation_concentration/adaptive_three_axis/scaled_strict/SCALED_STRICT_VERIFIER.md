# DRNAS – egzaktnа troosna spektralna provjera: granice metode

Nastavak bbf4e6cd22aef4e6efb535b2e31d1088ece8002b.
CNF-style reconstruction: exact arithmetic witness, strict scope, UNKNOWN if
not established. Periodic 2π box, solenoidal finite dyadic Fourier input,
three components; not R³ continuum theorem. ¾D₃ untouched. Global OPEN.

## 1. Integer transform instead of floating FFT decision

Let v(τ) = Σ_{j=0}^3 U_j τ^j / D, τ∈[0,1], D=2^B.
U_j are complex Gaussian integer Fourier coefficients. Hermitian symmetry,
divergence-free and zero mean checked exactly; user-supplied finite
input loader rejects malformed or unsupported coefficients.
Set W_j(k)=i k×U_j(k) exactly. Rotational quadratic polynomial coefficients
N_l=Σ_{i+j=l} U_i×W_j (convolution, integer complex).
Degree ≤6. On component cutoff K, use transform grid side N>4K
(next power of two), so no cyclic aliasing for any output |k_i|≤2K.

For prime p with root of unity for N and i_p²=−1, evaluate complex
coefficients twice (a±i_p b) in F_p. Convolve via separable 3D NTT,
recover real part (plus+minus)/2 and imaginary part (plus−minus)/(2i_p).
Primes: 998244353, 1004535809, 469762049 (verify prime and primitive
root 3 by exact trial division/order checks). CRT reconstructs
signed integer uniquely if product M>2Bmax where
 Bmax=(Σ_{j,k,c} |Re U_jc(k)|+|Im U_jc(k)|)
       max_{j,k} Σ_c (|Re W_jc(k)|+|Im W_jc(k)|).
This bounds every real and imaginary component of each N_l.
All modular arithmetic is exact integer; product/range/overflow guards
are checked. No nearest-integer belief in a floating FFT.
Reconstruction arithmetic 128-bit; current binary output is signed int64.
Nonzero beyond 2K, Hermitian, direct convolution samples, polynomial
energy Σ Re U*·N by each time coefficient checked exactly.
The exact spectral convolution is of the reconstructed polynomial,
not proof that a floating simulation trajectory is the exact PDE.

## 2. Scaled tests (same code verified again at largest sizes)

| active K | padded N³ | time coefficients | nonzero input modes across time | exact arithmetic |
|---:|---:|---:|---:|---|
|2|16³|4|496|all 729 output wavevectors direct cross-check PASS|
|7|32³|4|13496|26 deterministic direct wavevectors PASS|
|15|64³|4|119160|26 direct, full residual interval PASS|
|31|128³|4|1000184|26 direct; exact polynomial energy zero|
|63|256³|1|2048382|26 direct; exact energy zero|

Final 256³ state convolution ~16.5 seconds on tested cloud; final
128³ degree-3 convolution ~13 seconds. Timings are local, not speedup claims.
The 256³ padded test is a single reconstructed state, NOT a complete
256³ time evolution. Full slab exact residual interval tested through
K=15 (226972 nonzero residual modes), width ≤1.88e-19 for total
integrated L² squared interval using 2^-80 directed sums.
Wider degree-3 128³ test verifies all convolution coefficients via NTT/CRT
and energy polynomial, not full interval reduction on that size.
The actual dense K=63 state has 4,096,764 independent real solenoidal
degrees of freedom for fixed mean, not 256³ independent velocity DOF.

Boundaries:
• one prime insufficient for dense K7 slab: UNKNOWN_CRT_RANGE.
• two primes insufficient for K5 30-bit slab: UNKNOWN_CRT_RANGE;
  three primes give PASS.
• invalid divergence input is rejected exactly.
• on K5 with h=.0005, 32-bit input passes, maximum output integer
  8,386,385,877,011,944,527 < 2^63−1. 33-bit returns UNKNOWN because a
  signed int64 output cannot represent some recovered coefficients.
  This is representation capacity, not a physical limit. Widen
  output storage to multiprecision in a future version.
• resource cutoff beyond K63 explicitly UNKNOWN; no arbitrary
  global scalability claim. See guard JSON.

## 3. Full exact residual intervals

For τ=t/h, reconstructed polynomial residual
 r_l = (l+1)U_(l+1)/(hD) − P_k N_l/D² + ν |k|² U_l/D.
For nonzero k, P_k N_l=(|k|² N_l−k(k·N_l))/|k|²;
k=0 identity, exact mean checked. Rational common denominator per mode.
Integrate residual norm squared exactly using Σ_ij⟨r_i,r_j⟩/(i+j+1)
times h. For each mode use exact integer numerator via lcm(1,…,13);
sum down/up rounded values at 2^-80. Spatial sectors: bitmask of which
Cartesian cutoff is exceeded, each mode belongs to one sector.
H³ squared residual uses factor |k|⁶. Wiener X^-1 integral
upper uses 1/|k|≤1/max|k_i| and real+imag L¹ component sums,
monomial integral 1/(l+1). All comparisons in Python exact integers/Fraction.
No floating epsilon used to assert the certified interval.
Input error is separately bounded; it is not absorbed in residual.

## 4. Actual K5 first slab and reconstructed input

Source opt09.npz SHA256 f8bf231fd1b631e36d802d90665af2381d60d52ba03dc5b88d4969dff90e1181.
Real half-spectrum reconstructed by exact Hermitian averaging
(80 tiny binary64 adjustments, L1 total ≈7.50e-16), then exact Leray
projection of supplied binary rationals. This is the declared original
finite physical initial field; no assumption about unspecified modes.
Use vector potential A=i k×u/|k|², round at dyadic scale and reconstruct
i k×A to enforce exact solenoidality. Shared Hermite endpoint coefficients
are integer exact. The numerical RK4 predictor merely supplies
candidate endpoints/slopes; residual of the actual dyadic reconstruction
is checked independently. Initial 30-bit error upper X^-1
≈6.80736e-7 and H³ ≈3.96132e-6 from rational comparisons to original.
A0 reconstruction not silently reprojected or reset between chained slabs.

At ν=1e-4, h=.0025, 30-bit K5 cubic slab exact convolution via 3 primes.
Full residual interval computed; Wiener exponential criteria UNKNOWN.
At h=1e-8 same input passes Wiener continuation with bound 2.190e-5
<ν/2=5e-5. This is a true finite periodic continuation certificate
given standard strong local theory and the supplied finite input,
not a floating simulation accuracy guess.

## 5. Stronger H³ rigorous continuation (no ν^-1 inflation)

Use homogeneous Fourier H³ norm on mean-zero 2π torus, Parseval mean
normalization. v = reconstructed polynomial, e=u−v, Y=||e||_{dot H³}.
v_t+P(v·∇v)−νΔv=r,
e_t+P[(v+e)·∇e+e·∇v]−νΔe=−r.
For k=p+q:
 ||k|³−|q|³| ≤5(|p|³+|p||q|²), and |p+q|³≤4(|p|³+|q|³).
The transport (v+e)·∇Λ³e cancels in the strain-free total L² pairing.
Fourier convolution and Young (ℓ²×ℓ¹):
 ||[Λ³,a·∇]e||₂≤5(||a||_{dot H³}||e||_{X¹}+||a||_{X¹}Y).
 ||Λ³(e·∇v)||₂≤4(Y||v||_{X¹}+||e||_{X⁰}||v||_{dot H⁴}).
On the integer lattice, ||e||_{X¹}≤7Y and ||e||_{X⁰}≤6Y:
max-norm shell of radius n has 24n²+2 modes, |k|≥n;
∑|k|^-4≤24(7/4)+2(4/3)<49,
∑|k|^-6≤24(4/3)+2(6/5)<36 (elementary integral bounds).
Projection is bounded, viscosity is nonpositive in the error pairing.
Hence
 Y′≤ (98 V3+24 V4)Y+70Y²+||r||_{dot H³},
 with Vj exact upper bounds on sup of v's homogeneous H^j norms.
Use sums of coefficient norms in the polynomial, square root rounded up
with integer isqrt. Integrate residual by Cauchy:
 R3≤sqrt(h ∫||r||_{dot H³}²), exact enclosure.
Let C=Y0+R3,a=98V3+24V4,b=70.
Constant-radius bootstrap: C exp(h(a+bρ))<ρ.
Optimizing ρ gives ρ*=1/(bh); a strict method limit for these fixed
bounds if bh C exp(ah+1)≥1.
Sharper Bihari/Riccati: z=e^-at Y, z≤C+b∫e^as z² ds.
Thus if D_h=1−(bC/a)(exp(ah)−1)>0,
 Y(t)≤exp(ah) C/D_h on the whole slab (a=0 uses 1−bCh).
This bound controls H³ of exact u on its smooth prefix and continues
across the finite endpoint. No global proof; it can be very loose.
Method limit D_h≤0 means this particular sufficient estimate cannot
certify, NOT continuum singularity and NOT proof true error too large.
Two-sided exact exponential Taylor bounds: sum through n lower,
remainder ≤ next_term/(1−z/(n+2)) if z<n+2. No float comparison.

## 6. Tested K5 limits, B=30, each from same original data

| h | rigorous Riccati continuation | H³ error upper (display only) | tolerance .1 |
|---:|---|---:|---|
|.0001|PASS|.0003958664|PASS|
|.0005|PASS|.03249478|PASS|
|.0006|PASS|.09231545|PASS|
|.000625|PASS|.11976372|not certified|
|.001|PASS|5.75431|not certified|
|.00125|PASS|137.73408|not certified|
|.0014|METHOD_LIMIT|—|not certified|
|.0025|METHOD_LIMIT|—|not certified|

This tests distinct reconstructions at discrete h, not monotonicity of
all possible reconstructions. The tested tolerance boundary lies
between .0006 and .000625, continuation boundary between .00125 and .0014
for these specific estimates. The constant-radius test already reaches
METHOD_LIMIT at .001, while Riccati passes. At B32, h=.0005,
H³ error bound .01161845 (B30 .03249478). B33 storage guard as above.

## 7. Chained test, same initial trajectory, no error reset

Accepted 6 consecutive slabs h=.0001, endpoint polynomial integers
are EXACTLY next starting integers; previous rigorous upward-rounded
H³ error bound carried. Bounds:
.0003958664 → .001443548 → .004139792 → .011063724 →
.028835378 → .074410064.
Certified total time .0006 with tolerance .1. Seventh proposed
slab produces bound .191354058 and is NOT accepted for that tolerance.
No proof actual error exceeds tolerance; smaller step/improved bound
can be tried, cannot reset inherited error. All 7 polynomial
energy checks exact zero; no silent false PASS.
Three-prime, 64³ padded arithmetic on each slab.

## 8. Reproduction

Compile: g++ -O3 -march=native -fopenmp ntt3_cert.cpp -o ntt3_cert
Examples:
 ./ntt3_cert 63 1 7 dense - 100
 ./ntt3_cert 31 4 7 dense - 100
 ./ntt3_cert 15 4 5 dense slab15.bin
 python3 residual_interval.py slab15.bin
 python3 prepare_k5.py 15 30 1/10000
 ./ntt3_cert 15 4 5 file k5_h3.bin 0 k5_input.bin
Pass x0 and y0 from k5_input.json into residual_interval.py:
 python3 residual_interval.py k5_h3.bin 1/10000 1/10000 [x0] [y0]
 python3 method_limits.py k5_h3_residual.json
 python3 chain_test.py
For boundaries change h and output names. For strict modulus-budget test:
 ./ntt3_cert 15 4 2 file - 0 k5_input.bin 2
Output JSONs archived, giant arrays regenerated, original K5 opt09 included.
The code is a prototype, remaining practical issue memory/storage and
error accumulation. No assertion of global solver termination, no use of
¾D₃, global regularity OPEN.
