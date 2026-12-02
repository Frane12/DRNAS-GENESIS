# SIGNED-TRIAD31 — commutator cancellation in the high-band flux

Independent follow-up to RECORD-CUTOFF30 (#173) and CLOSURE29 (#172); no unmerged code imported. No new schedule, no change to autonomous memory or production registry.

Let u be real solenoidal and smooth, and w_R(k)=|k|^2 1_{|k|>R}. For the periodic volume-normalized Fourier convention define

    T(p,q,k)=Re[-i (u_hat(p) dot q) (conj(u_hat(k)) dot u_hat(q))], k=p+q.

Pressure projection disappears in the pairing with the divergence-free output coefficient. The nonlinear contribution to the high strain energy H=||S_hi||_2^2 is N_R=sum w_R(k) T(p,q,k). Incompressibility and reality imply T(-p,k,q)=-T(p,q,k): u_hat(-p) dot k=conj(u_hat(p) dot q), and the other scalar factor also conjugates. Consequently

    N_R = (1/2) sum (w_R(k)-w_R(q)) T(p,q,k).

This is exact; use all interactions with nonzero input AND output coefficients, not a truncation of the nonlinear term. For R3 with a unitary Fourier convention the identical argument uses a double integral and the common convolution normalization, provided the integrals converge absolutely (e.g. Schwartz fields). No direct finite-periodic to R3 inference.

For a pair, |(w_R(k)-w_R(q)) T| <= (w_R(k)+w_R(q)) |T|. Equal-weight interactions cancel completely; when both outputs are above the cutoff the weight difference is bounded by |p| (|k|+|q|). When both are below it the difference is zero. Crossing the sharp cutoff retains the full high weight and cannot be estimated by that small-difference bound. This is the usual skew-advection cancellation expressed for the particular high-band weight, not a novelty claim.

Summing the absolute paired contributions provides an available upper bound no worse than the unpaired triangle bound. Retaining the signed sum can be much sharper. RECORD30 still requires a uniform upper bound for W(T)=int H N_R/R^2 dt on prefixes of the actual smooth maximal interval. The identity itself does NOT establish that bound; neither cross-cutoff transfer nor large comparable-frequency interactions are known to be controlled by energy alone.

## Exact finite checks

Use four ORCH03 initial fields plus two explicit real solenoidal triad fields, both signs and cutoffs R=0,1,2. Check 36 rational catalogs, exact antisymmetry, complete pairs, independent projected convolution, pressure orthogonality, sign reversal, and the paired bound. Test both a strict gain and an equal-weight nonzero cancellation, a positive signed flux witness, and absence of bound violations in the catalog using four native CORE decisions and independent certificate replay. Ten tamper controls. Finite UNSAT does not prove a continuous time bound. No CDCL fallback. Global regularity UNKNOWN.
