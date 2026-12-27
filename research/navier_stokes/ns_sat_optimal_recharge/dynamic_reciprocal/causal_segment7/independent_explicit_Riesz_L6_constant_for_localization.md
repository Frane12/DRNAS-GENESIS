# Explicit conservative L6 Riesz constant for localization
This supplies one previously unevaluated constant in finite-radius regenerated gradient interpolation. No numerical sign or finite L★ claimed without all other bounds.
 
For real Schwartz f on R with Fourier support away from zero (dense in real L6; remove low Fourier by smooth broad kernel approximation, then approximate by Schwartz), take real Hilbert transform g=Hf, multiplier −i sign ξ. F=f+ig has only positive Fourier frequencies bounded away from zero. Therefore ∫F⁶=0 (zero mode absent from convolution), and real part expansion yields exactly
∫(f⁶−15 f⁴g²+15 f²g⁴−g⁶)=0.
Drop the nonpositive −15 f⁴g² term and Hölder:
||g||6^6 ≤||f||6^6+15||f||6²||g||6⁴.
For x=||g||6/||f||6, x^6≤1+15x^4; x≥4 impossible since x^6−15x^4≥x^4>1. Thus ||Hf||6≤4||f||6 and extend by density, consistent with usual L2 Fourier transform on common dense class. No optimal norm assertion. For real directional Hilbert transforms in R³, Fubini along lines gives same L6 bound4.
 
Method of rotations: R_j multiplier −ik_j/|k| can be written (2π)^-1∫_{S²} θ_j H_θ dσ(θ), since by rotation invariance ∫ θ sign(k·θ)dσ=2π k/|k|. Minkowski and ∫|θ_j| dσ=2π yield ||R_j f||6≤4||f||6 real. R_j maps real to real, so double product ||R_iR_j f||6≤16||f||6. Reconstructed gradient Gmult=∇curl L^-1 acts on real vector q by linear combinations of at most two such double transforms in each of 9 entries. Frobenius pointwise norm≤sum absolute entries, each q_l L6≤vector q L6, thus
||Gmult q||_{L6,F} ≤9·2·16 ||q||_{L6,Euclidean}=288||q||6 ≤300||q||6.
The explicit bound 300 may be used for C_G6 in actual normalized L6 interpolation (volume scaling does not change operator norm). This avoids L∞ CZ and unverified numerical vendor constants. Similarly Hess L^-1 scalar to tensor L6 bound≤9·16. These deliberately loose finite constants suffice for existential giant radius upper bounds; all cutoff derivative, modal and actual denominator constants still required. No extra physical budgets. GLOBAL REGULARITY OPEN.
