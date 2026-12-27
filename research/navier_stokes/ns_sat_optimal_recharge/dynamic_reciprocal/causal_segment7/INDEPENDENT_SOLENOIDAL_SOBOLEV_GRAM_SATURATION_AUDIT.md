# Independent solenoidal Sobolev and Gram saturation audit

## DOKAZANO (continuum; constant existence, not a numerical value)

Let C_S be the sharp scalar homogeneous Sobolev constant on R³, norm convention ||f||_6 ≤ C_S||∇f||_2. Define C_sol as the supremum of ||u||_6 / ||∇u||_2 over nonzero real divergence-free vector fields in homogeneous H¹(R³). Both this class and the homogeneous norm are interpreted in the usual L⁶ realization. We prove C_sol < C_S. This requires neither NS regularity beyond the individual smooth times nor a bound on energy.

Suppose equality held for the supremum. Take a divergence-free maximizing sequence u_n with ||∇u_n||²=1 and ||u_n||_6²→C_S². Componentwise Minkowski and scalar Sobolev give
  ||Σ_i u_{n,i}²||_3 ≤ Σ_i ||u_{n,i}²||_3 = Σ_i ||u_{n,i}||_6² ≤ C_S².
Both gaps tend to zero; hence each scalar deficit C_S²||∇u_{n,i}||²−||u_{n,i}||_6²→0. Pass to a subsequence so component energies →a_i, Σa_i=1, and choose one a_j>0. The scalar stability theorem of Bianchi and Egnell supplies a signed scalar Talenti approximation to component j converging in homogeneous H¹ after translation and critical dilation. This is the only external theorem used for the uniform gap. Use the same translation and dilation on the full vector, and, after a subsequence, a fixed sign for the leading component. Thus its absolute value converges in L⁶ to √a_j W for positive Talenti W with ||∇W||=1 and ||W||_6=C_S. Source: Bianchi–Egnell, A note on the Sobolev inequality, JFA 100 (1991), 18–24, DOI 10.1016/0022-1236(91)90099-Q. Primary paper https://people.dimai.unifi.it/bianchi/lavori/bianchi_egnell_sobolev.pdf .

For every active i with a_i>0 put g_{n,i}=u_{n,i}²/||u_{n,i}||_6². Then ||g_{n,i}||_3=1. The weight fractions w_{n,i}=||u_{n,i}||_6²/Σ_j||u_{n,j}||_6² tend to a_i. Minkowski saturation means ||Σ_i w_{n,i}g_{n,i}||_3→1. For a fixed active pair i,j, all other weights contribute at most 1−w_{n,i}−w_{n,j}; hence the pair's normalized convex combination has norm→1. Uniform convexity then implies ||g_{n,i}−g_{n,j}||_3→0 (the two weights are bounded away from 0,1). Inactive components tend to zero in L⁶. Consequently |u_{n,i}|→√a_i W in L⁶ for every i, using |√x−√y|²≤|x−y| for nonnegative scalars. This proves common profile localization rather than assuming it.

Take the weak homogeneous H¹ limit u and use local Rellich compactness in L² (the local L² bound follows from bounded L⁶), followed by an a.e. subsequence. Then |u_i|=√a_i W. For each i, u_i/W belongs to H¹_loc since W is smooth and strictly positive on compact sets. Its two allowed values are ±√a_i; its weak gradient is zero a.e. by the Sobolev level-set derivative property, and thus it is a constant on connected R³. Therefore u=eW with |e|=1. Distributional divergence-free passes to this limit because translations and common dilations preserve it. But div(eW)=e·∇W is nonzero for nonzero e and a nonconstant radial Talenti function. Contradiction. Thus C_sol<C_S. No numerical value or explicit separation factor is claimed, and no assertion is made that C_sol itself is attained.

Apply to both u and ω=curl u, since both solenoidal. For smooth H² finite-energy fields, using raw U=||u||², Z=||ω||²=||∇u||², A=||∇ω||²:
  ||u⊗ω||² ≤ ||u||_6² ||ω||_3² ≤ ||u||_6² ||ω||_2 ||ω||_6 ≤ C_sol³ Z^{3/2} A^{1/2}.
Thus the earlier Gram upper coefficient C_H=C_S³/2 can be replaced by C_sol³/2 when the normalization is cd0=U/(2ν²Z²): cd0 Z^{3/2}A^{1/2}=√(rK)/2, r=UZ/ν⁴, K=UA/Z². In particular η+Ctilde²/2=cd0||Qgrad(u⊗ω)||²≤(C_sol³/2)√(rK). This strictly improves the old universal coefficient, if the original C_S was sharp; if a different C_H arose by an independent sharper estimate, combine by the minimum, not by multiplying improvement factors. Existence of a strict improvement does not furnish a protected numerical decimal.

## DOKAZANO strict nonattainment of row projection

The rowwise gradient projection Qgrad is the orthogonal L² Fourier projection onto longitudinal row vectors. Equality ||Qgrad(u⊗ω)||=||u⊗ω|| implies every row u_i ω is curl-free. Thus distributionally
  ∇u_i×ω+u_i curl ω=0.
Sum these identities after multiplication by u_i. On {|u|>0},
  ∇|u|×ω+|u| curlω=0,
hence curl(|u|ω)=0. The same holds globally: |u| is locally Lipschitz for smooth u, its weak gradient vanishes almost everywhere on its zero set, and the product curl identity has no interface measure. Also ∇(u_i/|u|)×ω=0 on {|u|>0}; ω·curlω=0 there. Since |u|ω∈L², its vanishing curl makes it longitudinal in Fourier space, orthogonal to the solenoidal L² vector ω. Therefore
  0=〈|u|ω,ω〉=∫ |u||ω|².
This forces ω=0 a.e. on {|u|>0}, and on {u=0} all weak first derivatives of u_i vanish a.e. as well. Hence ω=0 globally. Solenoidal + curl-free + L² forces u=0. Thus projection saturation cannot occur in a nonzero smooth H² finite-energy field. Strict nonattainment by itself does not imply a uniform quantitative projection gap; the previous Sobolev argument independently provides a uniform nonquantitative gap.

## OTVORENO

This argument imposes no new J_E/A or D3 debit. The sharpened Gram feasibility condition still allows r→∞, and neither strict projection nonattainment nor the uniform nonquantitative Sobolev constant improves the time-integrability exponent. No cumulative projected pressure/strain/activation control has been proved; in particular this is not a proof of global regularity. Near-saturation temporal rigidity and the actual time-integrated source on the sharpened complement remain open. No universal curvature, monotonicity, preterminal energy floor, or bounded spectral K is assumed.
