# All-branch gap-free three-direction response: logarithmic renewal and distant pressure
2027-01-01. Same full unforced smooth finite-energy incompressible R³ Navier–Stokes ν>0. No bound on X_j. Uses audited reorganization de7c6348, all-branch palinstrophy f253a5cb, exact F=Sω gap-free ledger 98149550 and far stress Hessian b320535f. GLOBAL REGULARITY OPEN. ¾D₃ untouched. 

## 1. Required response peaks, even expensive B records
Let F=Sω, Q=||F||₂², M_mix=Σ_k∂_kS ∂_kω. The exact full PDE:
 (D_t−ν∆)F=−Hω−2νM_mix,
 (1/2)Q'+ν||∇F||₂²=S_F(t), S_F=−∫F·Hω−2ν∫F·M_mix. 
The local triple spectral moments W, P, |F|² of 98149550 distinguish the total physical response without arbitrary spectral-gap labels. No claim that Q is a kinetic-energy reserve or that mixed viscosity has a sign.

For any hypothetical sequence of infinitely many completed first-hit Z doubling records R_j=2^j R_0, I_j=[t_j,t_{j+1}], m_j=∫_I Z, τ_j=|I_j|, ordinary E'=-2νZ gives ∑m_j<∞; audited time upper τ_j≤3m_j²/(2a), a=2^19ν³. Thus T=lim t_j finite. All falls & returns retained.
 R_j≤∫_{I_j}∫ω·F≤(2m_j ∫_{I_j}Q)^(1/2).
At some actual s_j∈I_j,
 Q(s_j) ≥ R_j²/(2m_jτ_j) ≥ a R_j²/(3m_j³)
          = (2^19/3)(R_j^5/ν^6)/X_j³, X_j=R_jm_j/ν³.            (B1)
This is valid on A and B including arbitrarily rare expensive records. In A it implies the previous natural peak lower; in B the natural normalized peak may be small, but the physical peak still goes to infinity along s_j. It does NOT imply Q is monotone or tends to infinity at every time. No B upper smoothing assumption.

## 2. A single physical logarithmic regeneration ledger on ALL branches
For a fixed physical reference Q_*>0, divide the exact Q equation:
 (1/2)(log(1+Q/Q_*))' + ν||∇F||₂²/(Q+Q_*) = S_F/(Q+Q_*).    (B2)
Along s_j, using B1 and initial t_1:
 ∫_{t_1}^{s_j} S_F/(Q+Q_*) dt 
 = ½ log[(Q(s_j)+Q_*)/(Q(t_1)+Q_*)]+ν∫_{t_1}^{s_j}||∇F||₂²/(Q+Q_*)
 ≥ j log 2 + (3/2)log(m_*/m_j)−C,                           (B3)
where m_*=∑m_i finite and C combines the fixed dimensional scales. In A the logarithmic lower ≥(5/2)j log2−C_M. In general B1 gives B3 even if X_j wildly oscillates. This signed integral is unbounded on the actual peak subsequence, not necessarily monotone in t or convergent to infinity for every t→T. In particular its positive-time part has infinite integral. All spatial zones included through actual F,H, M_mix; no particular axis presumed continuously dominant.

## 3. Distant direct pressure cannot supply (B3), with no A bounds
Use the actual stress representation of full canonical H at each receiver x, splitting the Newtonian fourth derivative integral against u⊗u by true separation |x−y|≥d_j, with all omitted local/distributional terms in H_near. This receiver-dependent tensor split is exact additive attribution, not an autonomous donor-pressure PDE. From b320535f,
 ||H_far||∞≤C E₀/d_j^5.
Then
 |∫F·H_far ω|/(Q+Q_*)≤ C E₀/d_j^5 * (sqrt(Q)*sqrt(2Z))/(Q+Q_*)
 ≤ C E₀ sqrt(Z)/(sqrt(Q_*) d_j^5).                           (B4)
Here max_{Q≥0} sqrt(Q)/(Q+Q_*)=1/(2sqrt(Q_*)). Ordinary energy + finite T gives ∫sqrt(Z)<∞. Hence fixed-distance far direct pressure contributes finite absolute logarithmic work. Moreover choose b_j=∫_{I_j}sqrt(Z)>0, B_j=∑_{i≥j} b_i, d_j=d_* (B_j/B_1)^(1/10) for arbitrary fixed d_*>0. Then d_j→0 and
 ∑ b_j/d_j^5=(sqrt(B_1)/d_*^5)∑(B_j−B_{j+1})/sqrt(B_j)≤2 B_1/d_*^5.
Thus the entire direct pressure contribution outside a physically vanishing scale is absolutely summable in B2, regardless of rare B records. This is a trajectory-tail existence choice, not a causal predictor; no claim that d_j equals natural radius. Indeed by Z≤2R_j on I_j, b_j≥m_j/sqrt(2R_j). Audited radius r_j²≤Cν m_j/R_j implies d_j/r_j≥c m_j^(−2/5) R_j^(9/20)→∞ (fixed reference constants). Far direct pressure cannot supply B3; only close contributions at this scale and actual mixed-viscous geometry remain. Remote past influence on actual F, S,ω retained.

## 4. Alternative explicit far cap on natural R_j scaling, also B
For the actual q-based Hessian split at d_j=Λ_jℓ_j, ℓ_j=ν²/R_j, ||H_far||∞≤C R_j/d_j³. Use ∫|F| |ω|≤C||∇u||₃³≤C Z^(3/4)A₂^(3/4), A₂=||∆u||₂². All-branch f253a5cb:
 ∫_{I_j} A₂≤Cν^(−4)R_j² m_j,
 ∫Z³≤4R_j²m_j.
Temporal Hölder gives ∫ Z^(3/4)A₂^(3/4)≤ C R_j² m_j/ν³.
Thus
 (ν^6/R_j^5)∫_{I_j}|∫F·H_farω|≤C X_j/Λ_j³.             (B5)
Choosing Λ_j=(1+X_j)^(1/3)(1+j)^β, β>1/3, makes sum finite and d_j→0 because X_j≤C R_j by finite ∑m. Does not compare directly with B1 in B without additional normalization; B2–B4 solve the logarithmic far channel separately. Never add two far splits as different energies.

## 5. Remaining exact conditional class
On every infinite history, along s_j, near signed normalized renewal
 ∫ [−∫F·H_nearω−2ν∫F·M_mix]/(Q+Q_*) 
must be unbounded with the lower B3 up to a finite far error. A path for which that positive part is integrable (for such a splitting), or signed integral has uniform upper, cannot have a finite-time blowup (by smooth continuation from bounded enstrophy, absence of infinitely many first hits). This is trajectory-level sufficient criterion; not closure of the complete initial class, not an independent upper proved from ordinary energy. In particular no right to drop mixed visc term or assume near pressure uncorrelated with F. The genuinely open mechanism is renewal by near pressure and mixed spatial geometry, with all three directions and all material zones coupled.

DOKAZANO B1–B5, all-branch peak and logarithmic necessary source, remote-pressure exclusion at shrinking coarse physical scale. UVJETNO: regularity under an extra near-source bound. OTVORENO: that bound for arbitrary admissible data, both A/B and global regularity. ¾D₃ unchanged.
