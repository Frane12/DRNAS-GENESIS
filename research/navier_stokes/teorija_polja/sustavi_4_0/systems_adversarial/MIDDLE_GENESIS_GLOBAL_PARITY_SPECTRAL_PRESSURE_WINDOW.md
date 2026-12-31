# GENESIS — whole-field parity control and a joint pressure-source radius/frequency window

31.12.2026. Follow-up to [material-center parity](MIDDLE_GENESIS_MATERIAL_CENTER_PARITY_PRESSURE_RENEWAL.md), [recent high-speed channel](MIDDLE_GENESIS_JOINT_RECENT_HIGH_SPEED_PRESSURE_CHANNEL.md), and [killed-history gap](MIDDLE_CORE_ODD_PRESSURE_BLOCK_KILLED_HISTORY_GAP.md). Full unforced R³, ν>0. No prescribed shape or center, no assumption surrounding volume grows. One fluid, all returns, ¾D₃ untouched. GLOBAL REGULARITY OPEN.

## 1. Control the opposing-side mismatch over *all* centers, exactly

Write A(x)=∇u(x), X=||A||₂² and Y=||∇A||₂²=||Δu||₂². At any source x choose the actual material path through x at this time. For parity decomposition at its center, 
\[
 \nabla_y E_x(y)=\tfrac12[A(x+y)-A(x-y)],\qquad
 \nabla_y O_x(y)=\tfrac12[A(x+y)+A(x-y)].
\]
These are algebraic values of that one real field, not two fields evolved separately. For any offset y, Plancherel with unitary Fourier and Frobenius norm:
\[
 \int_{\mathbb R³}|\nabla E_x(y)|²dx=\int \sin²(k·y)|\hat A(k)|² dk,\quad
 \int|\nabla O_x(y)|²dx=\int \cos²(k·y)|\hat A(k)|²dk.
\tag{SP1}
\]
Orientation average over |y|=ρ: sin² average \( (1-\mathrm{sinc}(2ρ|k|))/2\), cos² average \( (1+\mathrm{sinc}(2ρ|k|))/2\), since spherical average of exp(i k·y) is sinc. Exact global integrated parity cost at any ℓ:
\[
 \begin{split}
 \mathcal E_\ell&=\int dx\int_{|y|<\ell}\frac{|\nabla E_x(y)|²}{|y|²}dy
 =2π\int |\hat A(k)|²\left[\ell-\frac{\operatorname{Si}(2\ell|k|)}{2|k|}\right]dk,\\
 \mathcal O_\ell&=2π\int |\hat A(k)|²\left[\ell+\frac{\operatorname{Si}(2\ell|k|)}{2|k|}\right]dk.
 \end{split}\tag{SP2}
\]
Continuous limits at k=0, Si(z)=∫₀^z sinc(v)dv. Both nonnegative, \(\mathcal E_\ell+\mathcal O_\ell=4π\ell X\). From \(0≤1-\mathrm{sinc}(2ρ|k|)≤C\min((ρ|k|)²,1)\),
\[
 \mathcal E_\ell≤C\ell\int|\hat A|²\min(1,\ell²|k|²)≤C\min(\ell X,\ell³Y). \tag{SP3}
\]
Thus large opposing-side mismatch at very short radii requires actual gradient spectral content there. For fixed ℓ, ordinary kinetic energy controls \(\int_0^T(\mathcal E_\ell+\mathcal O_\ell)dt≤4π\ell E(0)/ν\) for any prefix. Also \(\int \mathrm{tr}(\nabla E_x(y)\nabla O_x(y))dx=\frac14\int[q(x+y)-q(x-y)]dx=0\) for each y. Global *signed* total of the unweighted source difference is zero, but its receptor-weighted contraction need not vanish. This links geometric deformation, the complete frequency distribution and ordinary energy over **all** x, no chosen favorable core and no enumeration of points.

## 2. Same actual adjoint receptor: what remains weighted

The near odd force as prior MCP2 at each source point is
\[
 d_\ell(x)=-\frac1{2π}\int_{|y|<\ell}\frac{y}{|y|³}
       \mathrm{tr}(\nabla E_x(y)\nabla O_x(y))dy.
\]
For any real receptor vector h(s,x)=Z(s,x)∇F_K(u) (or previous high-speed convex gated test, |∇F|≤1), Cauchy **after** exact parity pairing:
\[
 |W_\ell|^2\le\frac{1}{4π²}\left(\int ds\,dx\,|h|\int_{|y|<\ell}
    \frac{|\nabla E_x|²}{|y|²}dy\right)
 \left(\int ds\,dx\,|h|\int_{|y|<\ell}
    \frac{|\nabla O_x|²}{|y|²}dy\right).
\tag{SP4}
\]
Same h, same source times; not products of unrelated maxima. An independent upper on this *weighted* mismatch product on some disjoint late blocks, strong enough below required signed lower plus D_B, would close that branch. SP2 alone cannot remove |h|, which depends on the same future strain through real transport/diffusion. No new energy reserve or claim that average parity must monotonically shrink.

A second exact view: transfer the odd difference to the receptor before taking absolute values, by x translation:
\[
 W_\ell=\frac1{8π}\int ds\int_0^\ell dρ\int_{S²}dθ
         \int q(s,x)\,\theta\cdot[h(s,x+ρθ)-h(s,x-ρθ)]dx.
\tag{SP5}
\]
At integration over x all shift boundaries disappear by finite energy and true smooth h; no assumption of constant h. The dangerous work thus requires genuine spatial receptor variation as well as pressure-source contrast. Both terms depend on actual pressure and geometry; no fixed donor/receiver assignment. 

## 3. Exact near pressure is a pressure-source spectral window, not any velocity cutoff

For fixed ℓ>0, Newton potential split \(p_<=(I-M_\ell)p\) (spherical averaging M_ℓ), so the genuine near acceleration
\[
 \widehat{d_\ell}(k)=-\frac{ik}{|k|²}(1-\mathrm{sinc}(\ell|k|))\hat q(k),\quad q=\mathrm{tr}(A²).
\tag{SP6}
\]
This is a multiplier on actual **quadratic pressure source q**, not on u. Low frequencies \(k≤\kappa/\ell\) cost ≤κℓ/6 by \(1-\mathrm{sinc}(z)≤z²/6\) (average 1−cos); high \(k>N/\ell\) cost ≤2ℓ/N. Full norm≤Cℓ. Sharp frequency cuts used only on L². 
With finite Λ≥4γ_K from O1, actual killed backward adjoint
\[
 Z(s)=\int_{t\in B,\ t≥s}U_V(t,s)^*G(t)dt,\quad
 \|Z\|_{L²_{s,x}}\le\gamma_K^{-1}\|1_BG\|_{L²_{t,x}}
\tag{SP7}
\]
by exponential L² contraction and scalar time convolution Young. The same holds for cutting to recent ages or a shorter source interval, domination by nonnegative scalar gap kernel. On a regular finite prefix the RHS finite; not asserted uniform in singular limit.
Hence on source interval J (including recent gate), exact H^0 pressure split error
\[
 |W_{\rm low}|+|W_{\rm high}|
 \le\frac{\ell}{\gamma_K}\left(\frac{\kappa}{6}+\frac2N\right)
 \|G_B\|_{L²_{t,x}}\|q\|_{L²(J\times\mathbb R³)}.
\tag{SP8}
\]
All full signed work from middle q retained. The whole-space inequality identifies the missing source/receiver concentration load
\(\ell\|G_B\|₂\|q\|₂/(\gamma_K nν²)\); it must not be assumed uniformly bounded from ordinary ∫X. If bounded on suitable blocks, fixed relative q frequency band suffices (choose κ small,N large) even with arbitrary moving spatial geometry. If large, that very joint concentration must be controlled; not just high velocity spectral tail. This is valid for both A/B as a conditional/observable reduction. No claim independent cap from SP8 alone.

## 4. In fast A, jointly exclude arbitrarily tiny and distant physical radii; keep a fixed q band

Conditional on prior A \(R_j\int_{I_j}Z_{\rm enstrophy}/ν³\) bounded, use receiver normalization u=(R_j/ν)U, y=(R_j/ν²)x, σ=(R_j²/ν³)(t−t_j) with ν_norm=1. From J1–J5 each late receiver requires ≥c_*ν²/4 in actual pressure history after gate. Initial term zero. Use convex speed threshold M_j~R_j/ν as before, so all source records earlier than fixed j−L have identically zero gated test. On common recent window of L+1 records, normalized durations and gradient higher Sobolev norms uniformly bounded by prior A smoothing; normalized U4, A∞, ∇A∞ and G_L², q_L² bounds hold. No uniform normalized full U₂ assumed. In normalized units ∇q∞≤C_A,L, and integrated adjoint mass ≤C_A,L; both measurable on same actual source/receiver. Thus for δ small fixed,
\[
 |d_\delta(x)|\le \frac{\delta²}{2}\|\nabla q\|_\infty,\qquad
 \left|\int Z_j^{rec}\nabla F\cdot d_\delta\right|\le C_{A,L}\delta²
\tag{SP9}
\]
by odd kernel subtract q(x) before absolute, integration of ρdρ. Physical radius δν²/R_j. The pressure part with sources beyond Bν²/R_j was paid by direct smooth radial average. For a sharp physical radius B in normalized units can instead use \(\|\nabla M_B p\|₂≤B^{-1}\|p\|₂\), since |k||sinc(B|k|)|≤1/B. Pair actual Z_j L² bounded by receiver G² over fixed window; \(\|p\|₂≤C\|U\|₄²\). Thus choose B large, δ small, then true sharp annular q-source pressure \(d_B-d_\delta\) contributes ≥positive fixed constant on every sufficiently late receiver (or subtract full D_B if using that block test with stated constants). The split is of scalar pressure force at source, not a physical wall. 

For both radii, apply SP6 and L² bounds on the same recent sources. A bounded normalized q/G concentration implies outside some fixed relative q band ε<|k|<N (in receiver units) the total error arbitrarily small: low multiplier bound (B²+δ²)ε/6, high ≤4/N and both integrate on fixed recent window. Therefore in A necessary signed pressure regeneration is jointly carried on:
- fixed count preceding record histories,
- source high velocities at fixed fraction of natural scale,
- donor-source distances between δ and B in normalized units,
- actual pressure-source q restricted to a sufficiently wide fixed relative frequency band.
One may first use exact physical annulus and then its band-limited version, with error accounted; frequency-projected q is not a new local field or independent pressure. No arbitrary smaller physical scale banned; just the *signed work* of sufficiently small and distant sectors is bounded. Restored unit factor ν². All choices fixed across late A records, path constants allowed. 

In addition SP4 on this same annulus and high gate forces nontrivial weighted even mismatch: \(\mathcal O^{h}_{\delta,B}≤C_{A,L,B}\) in normalized units from uniform A∞ and integral receptor mass, so a positive finite annular work entails \(\mathcal E^{h}_{\delta,B}≥c_{A,L,B}>0\). This is actual simultaneous opposite-side asymmetry, not a standalone spectral gap. Its mean dynamical suppression would contradict A. Never add this necessary mismatch as another energy debit.

## 5. On general B, observe exact window without assuming fast timing

The joint recent channel J5 applies with measured g_j=∆E_j/ν, source age τ_j and outer radius ℓ_j, any clocks. On each regular prefix ∥∇q∥∞ finite; set \(L_j^q=\int\|Z_j^{rec}(s)\|_1\|\nabla q(s)\|_\infty ds\). By SP9 absolute tiny-radius force≤δ_j² L_j^q/2. For any η>0 in ν² units choose 
\(\delta_j=\min\{\ell_j/2,\sqrt{2ην²/(1+L_j^q)}\}\) in fixed physical units (or dimensional constant replacing 1, same result). Then again only a genuine annular response is necessary, with measured lower radius. This is adaptive observational control, not universal lower length scale. The full fixed-relative-band A closure cannot be transferred blindly to B; B may have clocks oscillations and large concentration load. O1–O3 shorten old history on B without paying fresh load. 

## Status

DOKAZANO exact whole-space parity spectral identity, weighted sign-preserving receptor transfer and actual pressure-source multiplier, gap-controlled spectral tails and conditional A joint relative space/history/q-band necessity. B adaptive annular statement valid but not uniform. This unifies initial configuration-independent global spectral geometry with actual fluid history; no control by sampling arbitrary points or assuming fixed zone. **OPEN:** upper on the same weighted cross-parity response (SP4/SP5) or joint concentration load SP8, especially in the active finite annular q-band A and variable B. No numerical simulation done this step. No global proof; ¾D₃ untouched.
