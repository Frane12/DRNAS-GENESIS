# Axial signed pressure curvature: exact factorization and explicit endpoint sensitivity
25 December 2026. Preserve original raw pressure event and 0.5883 frozen forecast; no substitution for required continuum f″≤297 and f-error≤.001. These are exact reductions and conditional component error targets. Native jets still being reconstructed; R_rem open, 3/4 D3 untouched.

## Exact 12 terms before any magnitudes
For full vector pair raw pressure f=A·L d+e·L F (notations in 2968c11bb67da14eacce8acdee87e5089ad3d459), the two second derivatives are six terms each:
A″·Ld, A·L″d, A·Ld″, 2A′·L′d, 2A′·Ld′, 2A·L′d′;
e″·LF, e·L″F, e·LF″, 2e′·L′F, 2e′·LF′, 2e·L′F′.
Pressure accelerations actual A_U=−∂_1p(X), A_V=−∂_1p(Y) on the original invariant axial reflection pair. Both transverse symmetries imply n is exactly constant for the entire smooth axial history before coincidence; thus L′=L″=0, not approximate angular cancellation. Exactly six of the twelve terms vanish; no angular loss has been presumed for a non-axial or perturbed pair. The six remaining terms are κ[
a″q+2a′q′+a q″+e″F+2e′F′+eF″], 
with κ=13/4, positive U<V, q=U−V, h(v)=v³/(v+1), e=h(U)−h(V), a=h′(U)A_U−h′(V)A_V, F=A_U−A_V. U′=actual pressure+ν Laplacian, U″ actual material acceleration derivative, not pressure alone. p_t and p_tt from full differentiated Poisson. If n not constant, do not use scalar reduction.

## Common-relative cancellation as an exact polynomial numerator
Write M=U+V, g=V−U, D=(U+1)(V+1), meanA=(A_U+A_V)/2.
h(s)=s²−s+1−1/(s+1); h′(s)=2s−1+1/(s+1)²; h″=2−2/(s+1)³. The true divided difference Ce=M−1+1/D. Hence
h′(V)−h′(U)=g[2−(M+2)/D²],
Ce + (h′(U)+h′(V))/2 = 2M−2+(M+2)²/(2D²).
Put C=4(M−1)D²+(M+2)²>0 (equivalently 2D² times positive Ce+avg h′), N=2g(2D²−M−2). Then **f = P F0**, P=κ q/(2D²), F0=C(A_U−A_V)−N meanA. On preserved positive compression axis, q<0 and D>0 so sign reversal of f is exactly reversed sign reversal of F0. At root, normalizing by this nonzero factor preserves exact root and sensitivities; derivative sign/margin must still account for P. No new open condition introduced. Retain the unweighted f target rather than silently changing the event. In particular
f″=P″F0+2P′F0′+P F0″.
This is one alternative representation of the same 12 terms AFTER symmetry and algebraic cancellation, not additional physical terms. The first term contains full signed F0, which is small near the true event; do not bound its large cancelling parts separately. Let R=2D²−M−2; then
D′=(V+1)U′+(U+1)V′, D″=(V+1)U″+(U+1)V″+2U′V′,
C′=4M′D²+8(M−1)DD′+2(M+2)M′,
C″=4M″D²+16M′DD′+8(M−1)(D′²+DD″)+2M′²+2(M+2)M″,
R′=4DD′−M′, R″=4(D′²+DD″)−M″,
N′=2(g′R+gR′), N″=2(g″R+2g′R′+gR″).
F0″=C″F+2C′F′+CF″−N″meanA−2N′meanA′−N meanA″.
P′=κ/2[q′D⁻²−2q D′D⁻³], P″=κ/2[q″D⁻²−4q′D′D⁻³−2qD″D⁻³+6qD′²D⁻⁴].
The 2560 rational second-jet assertions compare directly with actual scalar h and h′ dual derivatives and six-term pressure curvature. Full actual pressure time jets still require independently verified velocity and pressure solutions; no f″ numerical estimate has been substituted for the needed rigorous max M.

Independent evaluation on existing actual N192 TRACE samples gives at .58 P=−.01863067642,F0=−51.29618020,f≈+.95568253505; .59 P=−.01817257870,F0=+10.19103184,f≈−.18519732824. Max reconstruction error across 12 samples 1.34e−14 (floating point, not interval enclosure). These show how large signed factors combine near zero. No finite differences used for f″.

## Explicit rational endpoint error budget, not yet attained
At both observed sign samples U≈1.6462/1.6644, V≈2.8141/2.8275, A_U≈1.8266/1.8123, A_V≈1.3567/1.3151. For a joint box U∈[1.64,1.67],V∈[2.81,2.83],A_U∈[1.81,1.83],A_V∈[1.31,1.36], exact uniform rational interval arithmetic of signed partials gives these conservative outward integer bounds:
|∂_U f|≤17, |∂_V f|≤11, |∂_A_U f|≤24, |∂_A_V f|≤33.
For example ∂_U f=κ[h″(U)A_U q+a+h′(U)F], ∂_V f=κ[−h″(V)A_V q−a−h′(V)F], ∂_A_U f=κ[h′(U)q+e], ∂_A_V f=κ[−h′(V)q−e]. Bounds computed from exact rational intervals before rounding: 16.536160784,10.140334562,23.569554235,32.253672651.
Thus if true endpoint errors each ≤10⁻⁵ and evaluator/time roundoff≤.00015, f error≤.001 (85×10⁻⁵+.00015=.001). The indicated boxes contain both observed endpoints with margin for these errors; no assertion they contain actual solution until endpoint errors are certified. For a true same-history approximate solution, need actual velocity field error E_u and pair error E_X, plus pressure gradient error E_p. E_U≤E_u+||∇ũ||∞ E_X, E_A≤E_p+||∇²p̃||∞ E_X, using outward moment bounds at the actual approximate evaluation. Same for other endpoint. This is a concrete quantitative component target, not a proof of 10⁻⁵ or of inherited error. 
A posteriori full residual propagation from t=0 remains required. Fixed Fourier cutoff/energy tail alone cannot certify f″ or endpoint errors. No restarting accepted polynomial interpreted as exact original trajectory. If finite bounds fail, use denser genuine validated samples with immutable forecast; no exact rounding claim yet.
