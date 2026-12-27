# Fixed-fluid late anchor: critical density mass escape and divergent entropy excess

**DOKAZANO, necessary consequences of a hypothetical finite maximal smooth H¹ NS solution on R³, ν>0.** Same fixed initial datum, same entire actual history, no reset or different initial configurations. This strengthens static fixed-datum entropy lower 9692055... and moving critical entropy d9f45fe... . It does NOT prove no such hypothetical history; high-density regenerated pressure/jerk remains open. No new J_E/A,¾D3.

## 1. Actual late anchor and ordered limits

Let T*<∞ hypothetical finite maximal time. Original kinetic U'=−2νZ, ∫0^{T*}Z finite, and local H¹ restart implies \(Z(t)\to\infty\) as t→T* (if bounded subsequence existed, restart over uniform lifespan contradicts maximality). No U positive lower assumed; U(t) descends to U_*≥0.

For any **fixed actual** anchor a<T*, solve passive vector \(\omega^{(a)}_{\rm old}\) on the same full u:
\[
(\partial_t+u·∇-\nuΔ)\omega_{\rm old}^{(a)}=0,\quad\omega_{\rm old}^{(a)}(a)=\omega(a),\quad
\omega_{\rm new}^{(a)}=\omega-\omega_{\rm old}^{(a)} .
\]
Then \(\mathscr L\omega_{\rm new}^{(a)}=Sω,\ \omega_{\rm new}^{(a)}(a)=0\), exact Duhamel split for fixed earlier actual state. No restarting NS: old part remains, its transported field included. Passive L² contraction and Kato convex amplitude inequality with cutoff as earlier give
\[
\|\omega_{\rm old}^{(a)}(t)\|₂²\le Z(a),\quad
\|\omega_{\rm new}^{(a)}(t)\|_1\le \int_a^t Z/\sqrt2
\le M_a:=\int_a^{T*} Z/\sqrt2=(U(a)-U_*)/(2\sqrt2\,\nu).
\]
Since ∫Z finite, M_a→0 as a↑T*. For fixed a, Z(a) finite and M_a>0 on nonzero history. This does not imply small L² or derivatives of new part. Vector pieces need not solenoidal; if reconstructing velocities, use curl L^-1 as prior, divergence-free automatically.

Let f=|ω|, f_o=|ω_old^a|, H_a={f>2f_o}, normalized \(\rho=f²/Z\). On H_a, f≤f_o+|ω_new| implies f≤2|ω_new|; complement contributes at most4Z(a)/Z. Hence
\[
m_a(t)=1-4Z(a)/Z(t),\quad
\int_{H_a}\rho\ge m_a,\quad
\int_{H_a}\sqrt\rho\le2M_a/\sqrt Z.
\]
At sufficiently late t for each fixed a, m_a>0. In particular for every fixed R>0 (units relative density), 
\[
\int_{\rho/Z\le R}\rho\le4Z(a)/Z+2M_a\sqrt R .
\tag{M}
\]
Take t→T* FIRST with a fixed, then a↑T*: obtain
\[
\boxed{\int_{\rho/Z\le R}\rho\longrightarrow0\quad\text{for every fixed }R>0.}
\]
This is actual escape of normalized enstrophy mass above every fixed critical relative density threshold \(\rho/Z\). It is stronger than initial entropy result where fixed a=0 only gave a small but nonzero bound on that mass. It is not a statement support fixed or fluid particle trajectories converge uniformly. Arbitrary transport, diffusion and orientation through same history retained. No assumption initial ω L¹.

## 2. Stronger entropy lower and excess divergence

Fixed ε>0, \(B_e=\int h_\epsilon(\rho), h_\epsilon(r)=(r+\epsilon)\log(1+r/\epsilon)-r\). Earlier convex decreasing \(g_\epsilon(x)=h_\epsilon(x^{-2})x²=(1+\epsilon x²)\log(1+1/(\epsilon x²))-1\); Jensen on actual \(\rho1_{H_a}/\int_{H_a}\rho\) gives
\[
B_e(t)\ge m_a\,g_\epsilon(2M_a/(m_a\sqrt Z)).
\]
For fixed a, \(s_a(t)=m_a²Z/(4\epsilon M_a²)\to\infty\), \(g=(1+1/s_a)\log(1+s_a)-1\ge\log s_a-1\). Because \(m_a\to1\) and \((1-m_a)\log Z=(4Z(a)/Z)\log Z\to0\), obtain with dimensionless fixed Zref>0
\[
\liminf_{t\to T*}[B_e(t)-\log(Z/Z_{\rm ref})]
\ge\log(Z_{\rm ref}/(4\epsilon M_a²))-1 .
\]
Now a↑T* drives RHS to +∞. Thus exact necessary
\[
\boxed{B_e(t)-\log(Z(t)/Z_{\rm ref})\to+\infty .}\tag{E}
\]
Do not exchange limits: constants such as Z(a), old H^s may diverge as a→T*; each anchor fixed before late limit. Proof uses only old finite L², never uniform old higher norm. Earlier record upper \(B_e\le C\log Z\) compatible with additive divergent excess; no contradiction.

For fixed critical reference coefficient d>0, define instantaneous \(e_c=d Z\), \(b_c=\log(1+\rho/e_c)\), \(C_{0c}=\int[\rho-e_c b_c]\), \(B_{ec}=\int h_{e_c}(\rho)\). M gives t=ρ/e_c→∞ in varying probability ρ dx; bounded function \(1-\log(1+t)/t\) tends1, so \(C_{0c}\to1\). Similarly fixed-reference C0→1. Earlier exact shift 
\[
B_e=\log(dZ/\epsilon)+B_{ec}-\bar d_b+(C_{0c}-C_0),\quad
\bar d_b=\int\rho\log[(\rho+dZ)/(\rho+\epsilon)].
\]
At high Z ensures dZ≥ε. Layer cake using actual M (letter m not running max here):
\[
0\le\bar d_b\le(4Z(a)/Z)\log(dZ/\epsilon)+2\pi M_a\sqrt d .
\]
For fixed a first term→0; then a↑T* gives \(\bar d_b\to0\). Thus sharper exact asymptotic
\[
B_e=\log(dZ/\epsilon)+B_{ec}+o(1),\qquad B_{ec}\to+\infty .
\tag{S}
\]
Actual excess over critical density threshold diverges at possible finite singularity, not merely mandatory log Z term. This is a genuine necessary fixed-fluid regeneration condition, not asserted sufficient to rule it out.

## 3. Mov ing critical reference and true record source price

For monotone record reference \(e_c=d\bar Z\), \(\bar Z=\max Z\) or \(\bar Z=M_B/U,\ M_B=\max UZ\), exact moving law from d9f45fe...:
\[
(B_{ec})'=2(C_{p,c}-\nu C_{d,c})-\nu I_{F,c}-(\log\bar Z)' C_{0c}.
\]
On **true contact states** \(\bar Z=Z\), actual \(C_{0c}\to1\), \(B_{ec}\to\infty\) by section2. No such claim off contacts (e_c may exceed actual dZ). With nonincreasing w(L)=1/(1+L) for respective record level L=log(M_Z/M_Z0) or product L_B, exact weighted identity
\[
(wB_{ec})'+w\nu I_{F,c}+wC_{0c}(\log\bar Z)'-w'B_{ec}=2w(C_{p,c}-\nu C_{d,c})
\]
retains all off-record gaps. Since record-growth measure supported on contacts and C0c→1 uniformly along all sufficiently late contacts (actual full-history limit), if L→∞ then
\[
\liminf_{t\to T*}\frac{2\int_0^t w(C_{p,c}-\nu C_{d,c})d\tau}{\log(1+L(t))}\ge1 .
\]
For product use \((\log\bar Z)'=L_B'+s'\), extra s term nonnegative but C0c lower not assumed off records. For Z-record equality direct. This sharpens previous fixed c_* lower **required source price** to asymptotic unit coefficient. Does not bound actual source above, therefore not a net deficit proof. At true contact final endpoint w Bec may contribute further positive cost if excess grows fast; do not assume.

Exact source transfer to original fixed-reference covariance/viscosity from earlier archive remains
\[
C_{p,c}-\nu C_{d,c}
=(C_p-\nu C_d)+\int d_b j-\nu\int d_b d_{\rm grad}-\bar d_b k .
\]
On contacts k≥0 actual last two nonpositive, ∫d_b j normalized paid; late \(\bar d_b\to0\) improves coefficient but not weighted \(-\bar d_b k\) off-contact absolute. Full off-contact return and movement retained. No new independent Fisher credit.

## 4. Energy-dependent sharper lower on true product records when U→0

Suppose U_*=0, s=log(U0/U)→∞, and actual product record t with U(t)Z(t)=M_B(t). For any fixed δ∈(0,1), take \(K=e^{\delta s(t)}\) and choose actual earlier time a=a(t) with U(a)=K U(t) (continuous strict decreasing for nonzero Z; K≤e^s). Then
\[
U(a)Z(a)\le M_B(t)=U(t)Z(t)\implies Z(a)/Z(t)\le1/K,\quad M_a=U(a)/(2\sqrt2\nu).
\]
The conditional Jensen **pointwise bound** holds for every actual such anchor (no uniform old H^s, no reset), so m_a≥1−4/K and
\[
B_e(t)\ge (1-4/K)\,g_\epsilon\left(\frac{2K U(t)}{2\sqrt2\nu(1-4/K)\sqrt{Z(t)}}\right)
\]
for K>4. Lower bound log argument gives asymptotically ≥(1−o(1))[\(\log(Z/Z_{\rm ref})+2(1-\delta)s+O(1)\)] at true product records. Taking δ↓0 yields
\[
\liminf_{\substack{t\to T*\\ \text{true product contact}}}
\frac{B_e(t)}{\log(Z/Z_{\rm ref})+2s(t)}\ge1 .
\]
If no late contacts, no divergent product record; assertion then vacuous. This is a stronger energy-dependent entropy lower, no hidden positive U floor. Does not imply corresponding upper or regularity. Since true product log Z≥s+L_B+constant, denominator logZ+2s is within fixed multiple of logZ; pressure normalized coefficient gains at most that order from this estimate alone.

## 5. Why small regenerated L¹ is not itself critical pressure absorption

Actual pressure decomposition from passive vector pieces: u_o,r=curl L^-1 ω_o,r, A_o,r gradients, high regenerated self \(H_{rr}=\nabla² L^{-1}\operatorname{tr}A_r²\). Late anchor M_a arbitrarily small gives L¹ amplitude bound only. Hardy div-curl bound \(\|H_{rr}\|_1\lesssim\|A_r\|₂²\) is not small relative to Z just from small L¹. Indeed across actual smooth solenoidal scaled fields \(u_\lambda(x)=\lambda u(\lambda x)\), ν fixed, \(\|\omega_\lambda\|_1=\lambda^{-1}\|\omega\|_1\to0,\ Z_\lambda=\lambda Z,\ \|H_{p,\lambda}\|_1=\lambda\|H_p\|_1\); any field with nonzero pressure Hess has invariant positive \(\|H_p\|_1/Z\). This is an analytical scaling obstruction to norm absorption by small L¹ alone, not example of divergent fixed-history renewal. Actual regenerated field not arbitrary compact field; its Duhamel temporal compatibility could impose stronger cancellation, not excluded by scaling argument. If scale a full actual solution and transported old/new split simultaneously, both obey exact NS scaling, so same norm issue can occur with actual regenerated part whenever it has nonzero pressure; still different data/histories, not fixed-fluid counterexample.

With ordinary CZ/GN, \(||H_{rr}||_p\lesssim Z^{1-\theta}A^\theta\) up to inherited actual moments, \(\theta=\frac32(1-1/p)\). Actual density pairing uses m^{3/(2p)} (even ignoring log), whose combined exponent θ+3/(2p)=3/2. Normalized physical time gives leading \(\frac U\nu m^{3/2}\), not controlled by original \(\int A/Z²\) and \(\int Z\) even with harmonic factor. Interpolating regenerated L¹ with gradients worsens exponent of A near concentration; arbitrarily small fixed constant cannot absorb a higher unknown power without actual extra relation. No future A or fixed sign assumed.

Earlier all-history low-output material jerk paid, plus inherited-self/cross sectors; true high-output/high-density regenerated self and pressure jerk remain actual temporal covariance obstruction. Tail result makes necessary density concentration stronger, not a way to ignore this remaining source. **GLOBAL REGULARITY — OPEN**, exact fixed-fluid regeneration constraint established.
