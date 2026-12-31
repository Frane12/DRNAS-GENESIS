# CORE: proizvoljna vertikalna jezgra, puni Lerayev povratni tok i nova globalna klasa

31.12.2026. Nastavak [N1–N9](MIDDLE_CORE_ARBITRARY_NONRADIAL_SLOW_2D3C_HANDOFF.md), [A1–A9](MIDDLE_CORE_NONLINEAR_2D3C_REFERENCE_GLOBAL_HANDOFF.md). FIZIKA FIRST: neto protok jezgre ne smije biti izmišljen neovisno o okolnim zonama. ¾D₃ netaknuto. Globalan opći problem OPEN.

## 1. DOKAZANO: uklonjen uvjet nultog meana vertikalne jezgre

Neka \(h_0(s,y)\in C_c^\infty(s;\mathcal S(\mathbb R²;\mathbb R²))\) proizvoljna horizontalno solenoidalna obitelj, i **proizvoljna** vertikalna \(\theta_0(s,y)\in C_c^\infty(s;\mathcal S(\mathbb R²))\), bez uvjeta \(\int\theta_0(s,y)dy=0\). U N1 više ne trebamo čak ni unaprijed zadanu Schwartz streamfunction h: za svaku horizontalno solenoidalnu Schwartz h, Fourier \(k·\hat h(k)=0\) i kontinuitet duž svih radijusa daju \(\hat h(0)=0\); finite first moment daje \(|\hat h(k)|\le C|k|\), te \(\|h\|_{\dot H^{-1}(\mathbb R²)}<∞\). Isto za sve fixed \(\partial_s^j h\). Točno su to početni uvjeti korišteni u N2–N7. Stoga dokazana stvarna 2D NS evolucija \(h(t,s)\) ima iste uniformne s-derivative/decay bounds. Nekompaktni u s profili zahtijevaju dodatne integrabilnosti; ovdje smooth compact parameter family.

Neka \(\theta_t+h·\nabla_y\theta=\nuΔ_y\theta,\theta(0)=\theta_0\). Nema zahtjeva na mean \(\theta\); ranije A4–A5 proof theta gradients i L3 decay nisu koristili mean zero, samo uniformne L1/3/∞ i mixed derivatives, iz regularnog advection-diffusion i integrabilnog h drifta. W=(h,θ) u scaled variables (y,s). Definiraj:
\[
\boxed{V_\varepsilon(t,x)=\Pi W(t,x_h,\varepsilon x_3),\quad u_0=V_\varepsilon(0)+w_0}
\tag{R1}
\]
gdje Π je obična **puna fizička 3D Lerayeva projekcija**. U scaled variables \(\Pi_\varepsilon=I-Q_\varepsilon\) s Fourier simbolom \(Q_\varepsilon(\xi_h,\zeta)=k_\varepsilon\otimes k_\varepsilon/|k_\varepsilon|²,\ k_\varepsilon=(\xi_h,\varepsilon\zeta)\); conjugation physical scaling daje isti Lp operator norm za 1<p<∞ nezavisno ε. V solenoidal, finite energy H^s i sve derivatives (Π bounded H^s). Ne tvrdimo fizikalnu legalnost W bez te korekcije. U pravilu V0 nije Schwartz na niskim frekvencijama (polynomial tails), ali smooth finite-energy H^s; ako se traži Schwartz initial data, glatko Fourier cut away from zero and infinity konvergira u H^s,L³. Puni p3 certifikat ima strogu L³ marginu, pa i te solenoidalne Schwartz approximacije cijele klase imaju globalnu regularnost. 

## 2. Cijena točne globalne projekcije bez uvjeta mean zero

\(Q_\varepsilon(h,0)=0\) jer div_h h=0. Za θ ne-nultog meana horizontalni auxiliary inverse gradient \(T_h=\nabla_hΔ_h^{-1}\) i \(\tilde H=(-\varepsilon T_h\partial_s\theta,0)\) zadovoljavaju div_ε(W+tilde H)=0. **Ne koristimo \(\tilde H\) kao canonical finite-energy field** (može biti izvan L² u horizontalnom presjeku; upravo stari problem). Ali za L³ procjenu je legalan: kernel \(y/(2π|y|²)\) locally L1 i away L3. Young split daje
\[
\|T_h f\|_{L³_y}\le C(\|f\|_{L³_y}+\|f\|_{L¹_y}).
\]
Sve fixed horizontalne/parametarske derivacije θ imaju uniformne L³_y,L¹_y bounds i compact s support iz prethodnog N7/A2–A5. Hence \(\|\tilde H\|_{W^{m,3}(dy\,ds)}\le C_m ε\) za fiksni m, derivacije commute. \(Q_\varepsilon(W+\tilde H)=0\) u L³ jer solenoidal distribution (zero-frequency polynomial excluded by L³), pa
\[
\boxed{\|V_\varepsilon-W\|_{W^{m,3}(dy\,ds)}
=\|Q_\varepsilon W\|_{W^{m,3}}\le C_m \varepsilon.}
\tag{R2}
\]
Ovdje V prebaceno u scaled variables. Iz W^{3,3}→W^{1,∞} u 3D, korekcije velocity i gradients su Oε in scaled L∞; **ne koristiti Q:L∞→L∞**. Actual V finite energy iz R1, ne iz formalnog \(\tilde H\). Fizički L³ korekcije ≤C ε^{2/3}.

## 3. Puni nonlinear reference defect, handoff i velika klasa

Projektiranje commute s \(\partial_t-\nuΔ_\varepsilon\), pa
\[
e_V=(\partial_t-\nuΔ_\varepsilon)V+\Pi_\varepsilon c_\varepsilon(V)
=\Pi_\varepsilon[(\partial_t-\nuΔ_\varepsilon)W+c_\varepsilon(W)+\nabla_\varepsilon p_h+c_\varepsilon(V)-c_\varepsilon(W)] .
\]
Prva četiri termova iz stvarne 2D NS horizontal + vertical advection daju točan \(\varepsilon\theta\partial_s W-\nu\varepsilon²\partial_s² W+\varepsilon e_3\partial_s p_h\). Kanonski 2D p_h iz Riesz, ∂s norm L³ bounded from h L6. Last cross source Oε scaled L3 by R2 and W uniform derivatives. Sve physical 3D mean/pressure interakcije relative A1 ostaju. Zato
\[
\|e_V(t)\|_{L³_x}\le C\varepsilon^{2/3},\quad
\int_0^{T_\varepsilon}\|\nabla V\|_\infty\le C+C\varepsilon T_\varepsilon,\quad
\|V(T)\|_3\le C\varepsilon^{-1/3}(1+T)^{-2/3}.
\tag{R3}
\]
Zadnja bound iz Π L³ bounded i N7/A5 decay W. Horizontalni ∇W∞ integrabilni; korekcija ∇∞ Oε, slow derivatives ε. Tε=ε^-3/5 balansira δr=ε^(2/3−3/5)=ε^1/15 s terminal L³ exponent (2/5−1/3)=1/15. Isti A1 nonlinear p3 certifikat s R=4.9922577 daje \(\mathcal Y(T_\varepsilon)\to0\) za w0=0 i \(\|V(T_\varepsilon)\|_3\to0\). Fiksan small L³ perturbation radius r* (ovisi o profiles,ν ali ne ε) ostaje, uz strict handoff. **DOKAZANO:** cijela obitelj (R1) za dovoljno spori smjer, arbitrary fixed amplitudes, arbitrary horizontal solenoidal Schwartz profile, arbitrary vertical core profile (including nonzero mean). \(\epsilon^{1/3}\|V(0)\|_3\to\|W(0)\|_{L³(dy\,ds)}\), arbitrarily large L³. Nonzero strong actual nonlinear source as N9 or A9 (Πε→diag(Π_h,1) a.e.). P3 common pressure, Gram, jojo/trzaj globalni budgets za fiksni član iz finita M,B. Nema općeg arbitrary 3D dokaza.

## 4. FIZIKALNO: gdje se nalazi pravi povratni tok?

Za t=0, \(m(s)=\int\theta_0(s,y)dy\) proizvoljan core net flow. V=Π W, sa smooth rapidly decaying W physical za svaki fiksni ε. Riesz double kernel gives far tail O(|x|^-3) of V (from cancellation on near part + W decay). Stoga plane integral V3 exists, divergence theorem with infinite horizontal cylinder: ∂_{x3}∫V3=0, boundary horizontal lateral flux vanishes (r*O(r^-3)). Plane integral→0 as |x3|→∞ from tail (integral O(1/|x3|)), pa
\[
\int_{\mathbb R²} V_3(0,y,s/\varepsilon)dy=0,\quad 
\int (V_3-\theta_0)(0,y,s/\varepsilon)dy=-m(s).
\tag{R4}
\]
Ovo nije zabrana stvarnog lokalnog protoka. Za fiksni disk jezgre r≤M, correction pointwise Oε iz R2, tako da neto protok u jezgri može biti skoro svaki željeni core flow. Okolne zone po cijeloj ravnini moraju nosti suprotan signed saldo. Globalni fluid nestlačiv točno. Ne imputiramo source van sustava, i ovo je početna fizička konfiguracija, ne claim about future sign all times.

### Egzaktni vanjski limit na horizontalnoj skali 1/ε

Neka y=Y/ε, x3=s/ε. Od \((V-W)_3=-\partial_{x3}²Δ_x^{-1}\theta_\epsilon\), gdje Δ^-1 kernel −1/(4π|x|), integracijom po dijelovima na source s:
\[
\varepsilon^{-2}(V-W)_3(0,Y/\varepsilon,s/\varepsilon)
=\frac1{4π}\int\frac{\partial_{s'}^2\theta_0(s',y')}{\sqrt{|Y-\varepsilon y'|²+(s-s')²}}\,dy'ds'.
\]
Za fiksni Y≠0, limit:
\[
\boxed{\mathcal R(Y,s)=\frac1{4π}\int\frac{m''(s')}{\sqrt{|Y|²+(s-s')²}}\,ds'
=\frac1{4π}\int m(s')\frac{2(s-s')²-|Y|²}{(|Y|²+(s-s')²)^{5/2}}ds'.}
\tag{R5}
\]
Dominated convergence split |y'|≤|Y|/(2ε) uniform away from singularity; outside rapid Schwartz tail, substitute Z=εy', factor ε^-2, source bound O(ε^N) on |Z|≥|Y|/2, kernel 1/d locally integrable in 3D, tail integrable choosing N large. No arbitrary return profile postulated. Near Y=0 \(\mathcal R=O(1+|\log|Y||)\), far Y^-3 due ∫m''=0. Integrate in Y disk radius R:
\[
\int_{|Y|\le R}\mathcal R\,dY
=\tfrac12\int m''(s')\big(\sqrt{R²+(s-s')²}-|s-s'|\big)ds'
\longrightarrow -\tfrac12\int m''(s')|s-s'|ds'=-m(s).
\]
So outer profile itself carries exact signed net return. It is not necessarily opposite at every point; actual geometry and slow parameter distribution matter. Ovo je fizikalno traženi okolni kanal u istom polju.

## 5. Kinetička cijena / Bessel logarithm, ne novi rezervoar

Na t=0, unitary Fourier in (y,s), \(Q_\varepsilon W\) only θ:
\[
\|Q_\varepsilon W\|_{L²(dy\,ds)}²
=\int\frac{\varepsilon²\zeta²}{|\xi_h|²+\varepsilon²\zeta²}|\hat\theta_0(\xi_h,\zeta)|²d\xi_h d\zeta.
\]
Fixed ζ≠0, radial integral r∈(0,1) of r/(r²+ε²ζ²) asymptotic log(1/ε); angular \(\hat\theta_0\) continuous at ξ_h=0. Replacing angular integrand by value at zero adds O(1) to logarithm after division by ε²ζ² (smooth derivative). Outside r≥1 cost O(ε²). Dominated after dividing ε² log(1/ε) via Schwartz decay ζ and bound log(1+ε^-2 ζ^-2) ≤ 2log(1/ε)+log(1+ζ^-2); small ζ weighted ζ² log. Thus scaled limit \(2π\int ζ²|\hat\theta_0(0,\zeta)|²d\zeta = (2π)^{-1}\int|m'|²\) by unitary convention \(\hat\theta_0(0,\zeta)=(2π)^{-1}\hat m(\zeta)\). Physical Jacobian ε^-1:
\[
\boxed{\lim_{\varepsilon\downarrow0}\frac{\|Q W_\varepsilon(0)\|_{L²_x}²}{\varepsilon\log(1/\varepsilon)}
=\frac1{2π}\|m'\|_{L²_s}².}
\tag{R6}
\]
Correction **removes** the orthogonal irrotational component, \(\|V\|²=\|W\|²-\|QW\|²\) (kinetic energy = half these norms). This is norm of required initial change, not new independent energy expenditure; no double counting or ¾D₃. It can be tiny even with finite opposite signed flux. Nonzero m compact ⇒ ∥m'∥²>0. If m=0, leading coefficient zero; no assertion exact lower log there.

### Exact Gaussian diagnostic

For pure initial θ0=e^{-|y|²-s²}, (R6) also valid Schwartz noncompact s at t0. (Global class theorem above compacts s; this is initial projection diagnostic only.) h arbitrary horizontal solenoidal, irrelevant to Q. Radial Gaussian Fourier gives exact angular factor
\[
\|QW_\varepsilon\|_{L²_x}²=(π/2)^{3/2}\frac{\varepsilon}{1-\varepsilon²}
\left[\frac{\log((1+\sqrt{1-\varepsilon²})/\varepsilon)}{\sqrt{1-\varepsilon²}}-1\right].
\]
Normalized by ε log(1/ε) limit (π/2)^{3/2}=1.9687012432, matching (2π)^-1∥m'∥². Evaluating exact formula (no time simulation):

| ε | norm² | normalized |
|---:|---:|---:|
| .1 | .399368378 | 1.734434827 |
| .01 | .0846342144 | 1.837808615 |
| .001 | .0129952249 | 1.881251483 |
| .0001 | .0017528307 | 1.903111782 |

Slow logarithmic convergence, not a purported local physical constraint on arbitrary initial data. 

**DOKAZANO:** R1–R3 regular class with arbitrary vertical core mean, R4–R6 exact canonical surrounding-zone return and finite initial correction cost. **OPEN:** arbitrary short vertical scale (ε not small), arbitrary 3D profiles without usable nonlinear reference; shared signed A/B block cap. ¾D₃ netaknuto.


## 6. CORE dodatak: stvarni finite-radius halo i raspodjela kinetičke cijene

Za fixed ρ>0, \(\int_{|y|<ρ/ε} (V-W)_3\) converges to disk integral R5, ne samo točkasto. Iz exact potential integral before limit, \(\int_{|Y|<ρ} [|Y-εy'|²+(s-s')²]^{-1/2}dY\le2πρ\) (radially decreasing kernel, translated disk integral maximized at centered). Dominated convergence using ∂s²θ L1, then integrate by parts twice in s':
\[
\boxed{F_\varepsilon(\rho,s)=\int_{|y|<ρ/ε}V_3(0,y,s/ε)dy\ \longrightarrow\ 
(H_\rho*m)(s),\quad H_\rho(s)=\frac{ρ²}{2(ρ²+s²)^{3/2}}.}
\tag{R7}
\]
The return component alone has limit Hρ*m−m. Indeed disk integral R5 = half m'' paired with sqrt(ρ²+(s-s')²)−|s-s'|, its second distribution derivative is ρ²/(ρ²+a²)^{3/2}−2δ(a). Hρ positive integral one, \(\hat H_\rho(\eta)=ρ|\eta|K_1(ρ|\eta|)\) in convolution multiplier convention (equivalent 2D Helmholtz resolvent, [NIST Bessel identities](https://dlmf.nist.gov/10.29)). As ρ→∞ flux→0 pointwise for compact m. For positive compact m, at a slow height **outside** support of m the return inside finite disk can be positive, not opposite to every point; \(\partial_\rho H_\rho=\rho(2s²-\rho²)/(2(\rho²+s²)^{5/2})\) shows annuli can change signs. Low |η| spreads over radii much larger than ε^-1. A fixed finite numerical box can miss order-one flux even with tiny correction energy. R7 is projected initial/reference geometry, cannot be prescribed onto actual later 3DNS history.

Stronger R6 error O(ε): in radial small-|ξ| part subtract \(|\hatθ(0,\zeta)|²\), the difference O(r) with Schwartz ζ constants, contributes O(ε²) to scaled integral. \(\log(1/(ε|\zeta|))-\log(1/ε)=-\log|\zeta|\) integrable with ζ² Schwartz, high |ζ| tail negligible, high r O(ε²). Thus physical \(\|QW_\varepsilon\|² =\varepsilon\log(1/\varepsilon)\|m'\|²/(2π)+O(\varepsilon)\).
For vertical part alone the Fourier integrand projection fraction is **squared**; radial integral \(\int_0^\infty r\, a^4/(r²+a²)^2dr=a²/2\), a=ε|ζ|, with Schwartz sup |θhat|. Hence \(\|(QW_\varepsilon)_3\|²=O(ε)\) physical and the log term belongs to horizontal correction. Same actual initial fluid. No new energy reserve.
