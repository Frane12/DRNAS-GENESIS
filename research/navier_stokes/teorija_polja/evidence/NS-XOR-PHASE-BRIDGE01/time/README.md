# Six-mode XOR: exact activation on one periodic continuum flow

Run python3 verify.py (standard library only). Finite normalized-volume Fourier sums over T³=[0,2π]³ use rational arithmetic; printed decimals describe exact comparisons, not rounding-based decisions. No new DNS, and the residual sums include every generated mode, not a Galerkin band.

For the specified six nonzero positive wavevectors e1,e2,e3,e1+e2,e2+e3,e1+e2+e3, take positive Fourier hats i times, respectively, (0,1,0),(1,0,1),(1,1,0),(-1,1,-1),(1,1,-1),(1,2,-3), with the negative coefficients given by reality. At ν=1/10, the initial volume averages are E=25, Z=59, P=28, D=310, and the physical H=Z'=P−νD has H(0)=−3 and H'(0)=128129/225. The certificate concerns the full unforced periodic PDE for this datum.

## Rational all-mode error

Build the degree-three Fourier Taylor polynomial v starting at the exact initial datum for v' = νΔv + B(v,v), where B(a,b)=−Leray(a·∇b) is computed by full convolution. Expand R=v'−νΔv−B(v,v), check exact cancellation below t³, and use every residual mode from degrees 3 through 6. Bound V_j=sup norm(∇^j v) in L∞ using the Bernstein control points in Fourier ℓ¹_j, j=0,1,2,3.

For the same exact smooth solution u, e=u−v, X=||Δe||₂, Y=||∇Δe||₂. The H² inner product after differentiating e twice cancels both leading transport terms and removes Leray from the pairing. The linear commutators cost (3V₁+3V₂+V₃)X²: v transporting e costs 2V₁+V₂ and e transporting v costs V₁+2V₂+V₃ by tensor Cauchy and mean-zero Poincaré. The remaining self-transport costs 3||∇e||∞ X². The Fourier shell bound ∑_{k≠0}|k|⁻⁴<52 (shell population 24n²+2, and the sums of n⁻² and n⁻⁴ each less than 2) gives ||∇e||∞≤√52 Y. Young absorbs νY² and leaves 117X⁴/ν. Hence
X' ≤ (3V₁+3V₂+V₃)X +117X³/ν +||ΔR||₂.
This scalar inequality also holds at X=0 in the upper-right sense. Bootstrap X<b from X(0)=0, A=3V₁+3V₂+V₃+117b²/ν. With exact nonnegative coefficient majorant ||ΔR(s)||₂≤∑_{j≥3}r_j s^j, I(t)=∑r_j t^(j+1)/(j+1), the exponential convolution gives
X(t) ≤ I(t)/(1−At/5)
whenever Ah/5<1 and t≤h. This follows by termwise integration and (j+2)…(j+k+1)≥5^k. If at h the bound is strictly less than b, a first contact is excluded; bounded H² and standard local continuation guarantee the same smooth solution through h. No error is reset when using several sign-verification slabs.

## Rigorous H sign and enstrophy gain

H(v) = ⟨−Δv,B(v,v)⟩−ν||Δv||₂² is an exact scalar polynomial of degree at most nine. Its first variation about a polynomial field v has Fourier adjoint g calculated exactly and dual norm at most sqrt(∑|g_k|²/|k|⁴). The checker independently verifies the adjoint against direct derivative expansions in two directions. Expanding the quadratic/cubic remainder in e gives upper error
G X + (V₀+V₁+V₂+ν) X² +8X³,
using mean-zero Poincaré and ||e||∞≤√52||Δe||₂. With G at time a, control it uniformly up to T via
G(T) ≤ G(a)+(9V₁+2V₀+2V₂+2ν)||Δv_t||_(L∞ L²)(T−a).
This is the six mixed terms of the cubic first variation difference plus the quadratic viscous variation; each has one e, one v endpoint and one δ=v(T)-v(a), with bounds 8V₁,V₀,V₁,V₂,V₀,V₂ times ||Δe||₂||Δδ||₂. The norm of Δv_t is again bounded by exact Bernstein control points. The slab lower bound uses the Bernstein minimum of H(v) minus the endpoint majorant of the error; the exact solution and its global t=0-anchored error are unchanged by subdivision.

The sign replay verifies H(.005)<−.1804 and H(.006)>.3388, so a sign transition lies in (.005,.006), not necessarily the first or unique one. H>.25 everywhere on [.006,.009], H(.009)>1.26 and Z(.009)−Z(.006)>.0016. A separate wider envelope proves H>.106 on [.006,.010]. Extending the same degree-three method to .015 returns UNKNOWN_BOOTSTRAP (the residual-time majorant is about .01473); no later cessation or monotonicity of H is claimed. This is a one-datum periodic continuum certificate, not a result on R³ or arbitrary-data regularity.
