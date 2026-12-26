# Comparable scalar reconstructed stock: uniform subcritical time exposure
An actual uniform L^p_t norm bound for the signed aggregate receiver stock reconstructed in ANCHORED-COMPARABLE-SCALAR-STORAGE-PRODUCTION-AUDIT.md. No endpoint bound, no inference of uniform comparable pressure or continuation.

Let T(t)=Σ ζ_j(t) T_j(t) be the actual scalar comparable receiver sum reconstructed before subtracting original input/source subdivisions, with smooth adaptive upper receiver and fixed lower complement as in previous note. Each full scalar increment symbol has magnitude ≤C min(1,(r_j |k|)^2). Original high scalar constant receiver if included as separate term is supported |k|≥1/r_j and uniformly bounded there, so obeys the same envelope. Actual scalar additional masks are all bounded multipliers; ζ_j bounded by one. For each k the dyadic shell sum therefore obeys
|T(k,t)|≤C Σ_{j≥0} min(1,(R0 2^-j |k|)^2).
For small |k| this is O(|k|²); for large |k| it is ≤C log(2+|k|), by splitting shells at r_j|k|≈1 and geometric summation of finer shells. Constants uniform in Q, d, reactivations, adaptive and sharp/smooth masks, finite truncation.

For any fixed 1/2<s≤1, sup_{k≠0}|k|^(1/2−s)|T(k,t)|≤C_s. Hence by Fourier multiplier on L² and homogeneous Sobolev embedding on R³,
||Tu||₃≤C||Tu||_{Ḣ^(1/2)}≤C_s||u||_{Ḣ^s}≤C_s E^((1−s)/2) Z^(s/2).
No Lp multiplier boundedness asserted; the Sobolev is on the actual projected field. Since ||h||_(3/2)=||u||₃²≤C E^(1/2) Z^(1/2), the signed stock F=⟨h,Tu⟩ obeys
|F(t)|≤C_s E^(1−s/2) Z^((1+s)/2).
For any 0<p<4/3 choose s>1/2 with p(1+s)/2≤1, s≤1. Then
∫₀ᵗ |F|^p≤C_{s,E0} T^[1−p(1+s)/2] (E0/ν)^[p(1+s)/2],
uniform in all record and resolution parameters. The original signed moving-boundary theorem applies independently to the stock differentiation. This is stronger than just L1 exposure of this reconstructed signed receiver stock, but still does not bound F(t) uniformly or rule out arbitrarily narrow high peaks. The limiting exponent p=4/3 is not claimed (log multiplier loses endpoint s=1/2 in this proof).

For the full reconstructed pressure telescope, exact C(T)=⟨h,[u·∇,T]u⟩ is the filtered radial transport in the preceding note, V(T) exact matched pair viscosity, and the known input/source overlaps removed algebraically. The exposure estimate is not an estimate of C,V or the true critical diagonal pressure. Taking distributional time tests would retain the uncontrolled derivative of the test; no signed prefix production bound follows from exposure alone. No new transport cancellation or stock coercivity claim. The actual comparable scalar source, unmatched masks and other residuals remain open; ¾D3 whole.