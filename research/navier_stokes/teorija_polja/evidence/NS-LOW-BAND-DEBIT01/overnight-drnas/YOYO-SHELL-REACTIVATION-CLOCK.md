# Actual shell reactivation clocks (no new spectral mask)

Full smooth unforced NS on R³, same initial data, all intervals before any possible first singularity. Independent NEMESIS review completed, including exact Fourier constants. No global proof. We focus on genuine cumulative costs of reactivation, rather than inventing another residual partition.

Notation: Fourier transform û(k)=∫e^(-ikx)u(x)dx, inverse factor (2π)^−3. F=−P div(u⊗u) is the true nonlinear force (not normalized Riccati F here), P=Leray. For Q_n=2^n λ, n≥0, u_n=orthogonal sharp Fourier shell [Q_n,2Q_n), e_n=||u_n||₂²/2, Z_n=||∇u_n||₂²/2. Then e_n'=T_n−2νZ_n, T_n=Re⟨F_n,u_n⟩. E=||u||²/2, Z=||∇u||²/2, D=||Δu||². Let M(t)=sup_{s≤t}Z(s), E clock C_E=E0/(2ν), and prior exact weighted D clock ∫AD≤C_D, A=M^−4/3 Z^−2/3 (nontrivial Z0>0). All constants independent of any spatial discretization or horizon.

## M. Exact Fourier fractional forcing cost

With q=k−p, |Fhat(k)|≤|k|(2π)^−3 ∫|û(p)||û(q)|dp. Weighted Cauchy gives
|Fhat(k)|²/|k| ≤ |k|(2π)^−6 [∫dp/(|p|²|q|²)] ∫|p|²|q|²|û(p)|²|û(q)|²dp.
For k≠0 the scalar convolution is π³/|k|: use 1/(ab)=∫₀¹[sa+(1−s)b]^−2 ds; complete the square in p to |p−(1−s)k|²+s(1−s)|k|², radial ∫R³ (r²+d²)^−2dp=π²/d, then ∫₀¹[s(1−s)]^−1/2 ds=π. Nonnegative Fubini, Plancherel, convolution integral give
||F||Ḣ^−1/2² ≤ [π³/(2π)^3] ||∇u||₂⁴ = (1/8)||∇u||₂⁴,
thus ||F||Ḣ^−1/2 ≤ Z/√2.
This bound uses full continuum force. It is finite even if deformation/pressure have bad signs. In particular ∫||F||Ḣ^−1/2 ≤ C_E/√2 uniformly. For outputs |k|≥K, at least one of |p|,|q|≥K/2, so the same proof retaining the tail gives ||P_{≥K}F||Ḣ^−1/2² ≤ (1/4)||∇u||²||∇P_{≥K/2}u||² = Z Z_{≥K/2}. Dominated convergence by ∫Z proves vanishing tail in this cumulative forcing norm at a fixed smooth lifetime supremum T*, but no extra power of K or singularity criterion.

## N. Finite weighted absolute transfer, individual shell recurrence, all-shell bound

By Cauchy and Q_n^−1 ≤2|k|^−1 in its shell,
Σ Q_n^−1/2 |T_n| ≤ √2||F||Ḣ^−1/2||u||₂ ≤ √(2E0) Z.
Hence
∫Σ Q_n^−1/2 |e_n'| ≤ [√(2E0)+2νλ^−1/2] C_E.
This is ℓ¹ weighted total variation uniform in all shell counts, stronger than a per-shell estimate. Each fixed shell has finite total variation throughout the maximal smooth interval; it has a finite limiting energy as t approaches its endpoint. If the smooth interval is infinite, ∫e_n≤Q_n^−2 C_E also proves e_n→0. This last assertion assumes an infinite smooth lifetime; it cannot prove one.

Unsafe amplitude threshold a_n=√Q_n||u_n||₂≥εν, equivalent e_n≥e_*=ε²ν²/(2Q_n). For any η∈[0,1), define hysteretic reactivation intervals from last hit of e_n≤ηe_* to first hit of e_n=e_*; within each, intervals at a given shell are disjoint and the endpoints cost positive variation (1−η)e_*. Starting already unsafe is not counted. Thus Σ N_n/Q_n^(3/2) ≤ 2[√(2E0)+2νλ^−1/2] C_E /[(1−η)ε²ν²]. No infinite fixed-amplitude reactivation at any fixed shell, but tiny threshold oscillations without hysteresis are not excluded.

A stronger amplitude-clock bound does not count energy of every shell independently. The diffusion semigroup contraction and the differential norm inequality on each shell give (||u_n||₂)'≤||F_n||₂ a.e. (zero norm handled by Lipschitz norm/Duhamel). Each reactivation has growth (1−√η) εν/√Q_n in the norm, hence
(1−√η) ε ν N_n/Q_n ≤ ∫_0^T Q_n^−1/2||F_n||₂dt.
Taking ℓ² across n and using Minkowski and the M lemma yields
||(N_n/Q_n)_n||ℓ² ≤ C_E/[(1−√η) ε ν].
For any one such interval I, Q_n^−1/2||F_n||₂≤√2||F||Ḣ^−1/2≤Z, so ∫_I Z≥(1−√η) εν/Q_n. This is a true lower energy-clock price on a same-flow reactivation interval. Use ℓ² global bound above to account for overlapping intervals; do NOT sum individual lower prices over overlapping intervals as if independent. This improves the simpler per-shell price proportional Q^−3/2 to Q^−1, but remains summable on a disjoint sequence of increasing dyadic frequencies.

## O. Record-normalized critical spectral-energy variation, all scales

Using Plancherel, |k|≥Q_n and |k|<2Q_n on the shell,
Σ Q_n |T_n| ≤ ||F||Ḣ^−1/2||u||Ḣ^3/2
≤ 2^(−1/4) Z^(5/4)D^(1/4), by spectral Cauchy for ||u||Ḣ^3/2²≤||∇u||||Δu||. Then
M^−1 Z^(5/4) D^(1/4) = (AD)^(1/4) Z^(3/4) (Z/M)^(2/3)
≤ (AD)^(1/4) Z^(3/4).
Similarly ΣQ_n Z_n≤sqrt(ZD/2), and
M^−1 Z^(1/2)D^(1/2) = (AD)^(1/2) Z^(1/2) (Z/M)^(1/3).
Therefore actual absolute variation of the critical shell energy normalized by running record is finite:
∫₀^T M^−1 Σ Q_n |e_n'| dt ≤ 2^(−1/4) C_D^(1/4) C_E^(3/4) + √2 ν C_D^(1/2) C_E^(1/2) = C_var.
No derivative of M or masking needed, no consumption of geometric K reserves. For the disjoint within-shell hysteresis intervals I_{n,j}, monotone M gives
∑_{n,j} 1/M(t_hit(n,j)) ≤ 2 C_var /[(1−η)ε²ν²].
This is an all-shell, arbitrary-overlap count bound from the actual full dynamics, with the exact running-record weight. It excludes infinitely many hysteretic reactivations while M stays below any fixed finite level, rather than just at one shell. It is NOT a uniform *unweighted* count. Cross-shell time overlap is already included by Tonelli in the summed variation.

An additional exact consequence: b_n(t)=Q_n e_n(t)/M(t) has finite ℓ¹ total variation. M is locally absolutely continuous and nondecreasing. By spectral Cauchy ΣQ_n e_n≤√(E Z)≤√(E0 M). The extra normalization derivative term is bounded in time by ∫ M′M^−2 ΣQ_n e_n≤√E0∫ M′M^−3/2≤2√(E0/Z0). Thus b has an ℓ¹ endpoint as the smooth interval ends; if M→∞ then ||b||ℓ¹≤√(E0/M)→0. This latter fact demonstrates why the normalized topology cannot itself prohibit an unbounded cascade.

## Precise limitation (not an NS counterexample)

Unsafe at Q implies Z≥ε²ν² Q/2. The above rigorous prices decay as Q^−1 or M_hit^−1; one event per dyadic shell Q_n with M_hit~Q_n, duration Q_n^−2, threshold energies ~Q_n^−1, contributes finite sums to every weighted count and the previous unsafe occupation Σ Q_n |I_n|. Thus these necessary estimates do not prohibit a cascade across infinitely many increasing scales. This is a numerical sequence of admissible *costs*, not a constructed NS solution or proof that arbitrary such trajectories solve all identities. No new universal assumption is asserted. Crucial residual remains cumulative geometric K/Hessian and recent unsafe HH signed feedback. The physical shell recurrence lemma has genuinely been proved without claiming it solves high-frequency K. No further DNS, no Git write, preserve earlier evidence.
