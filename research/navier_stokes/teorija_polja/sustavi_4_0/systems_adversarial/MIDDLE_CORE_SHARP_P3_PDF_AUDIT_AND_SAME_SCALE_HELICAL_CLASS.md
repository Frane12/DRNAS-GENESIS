# DRNAS — CORE audit jačeg p3 kriterija, fiksne amplitude i preklapajuća klasa iste skale

31.12.2026. **DOKAZANO GLOBALNO REGULARNO za izričito navedene klase. Opći Clay problem OPEN; A/B općenito OPEN; ¾D₃ netaknuto.** Neovisni analitički audit dostavljenog 10-straničnog PDF-a *DRNAS_p3_velika_klasa_i_Gram(1).pdf*, nastavak [heat-reference klasa i stvarnog 3D testa](MIDDLE_CORE_HEAT_REFERENCE_OVERLAP_PRESSURE_AND_JERK.md), [p3/p4](MIDDLE_CORE_PRESSURE_MOMENT_FIRST_REGULAR_CLASS_AND_JERK.md) i [terminalnog momentnog Grama](MIDDLE_CORE_TERMINAL_MOMENT_FAMILY_PRESSURE.md).

## 1. CORE PASS jačeg p3 pressure kvadrata

Za solenoidalni v, \(r=|v|,\ A_{ij}=\partial_j v_i,\ D_g=\int r|A|²,\ D_m=\int r|\nabla r|²,\ D_\parallel=\int r(\hat v\cdot\nabla r)²,\ D=D_g+D_m\). PDF (3):
\[
\int [r\,\operatorname{tr}(A²)+\nabla r\cdot A v]=0.
\]
Integriraj j derivaciju u \(\int r\partial_jv_i\partial_i v_j\); drugi član nestaje po div v=0, prvi je baš \(-\int\nabla r\cdot Av\). Nule regularizirati. U bazi s prvom osi \(\hat v\), \(A=\begin{pmatrix}a&z^T\\h&M\end{pmatrix}\), \(\nabla r=(a,z)\), \(\operatorname{tr}M=-a\). Nulti integrand \(r(2a²+3z\cdot h+\operatorname{tr}M²)\). Dovrši kvadrat s λ=5/9:
\[
D=\int r[\tfrac52(1+\lambda)a²+(2-\tfrac94\lambda²)|z|²+|h+\tfrac32\lambda z|²+
(1+\lambda)|\operatorname{sym}M+\tfrac a2 I_2|²+(1-\lambda)|\operatorname{skew}M|²].
\]
Zato točno \(D\ge(47D_m+93D_\parallel)/36\ge\rho\sqrt{D_mD_\parallel}\), \(\rho=\sqrt{47\cdot93}/18\). To je **integralna** geometrijska cijena iz potpune solenoidalnosti, ne pointwise vanjski dodatak.

Tlačni \(J_3=\int p\,v\cdot\nabla r\); \(\int r² v\cdot\nabla r=0\). Koristi \(F=v⊗v-r²I/3\), \(\mathcal R F=p+r²/3,\ |F|=\sqrt{2/3}r²\). Na simetričnim tenzorima bez traga L² norm operatora ≤\(\sqrt{2/3}\). Za realni traceless F, dvije nezavisne uniforme θ,φ na S²:
\[
\mathbb E|\theta^TF\phi|^4=(\operatorname{tr}F²)^2/75+2\operatorname{tr}F^4/75=2|F|^4/75
\]
jer tri vlastite vrijednosti imaju zbroj nula (\(\operatorname{tr}F^4=\frac12(\operatorname{tr}F²)^2\)). Za kompleksni F gornja iz Minkowskog za realni i imaginarni kvadrat. Rotacija dvaju Hilbert operatora daje \(C_4=4(1+\sqrt2)^2(2/75)^{1/4}\); realnu Hilbert normu na kompleksni slučaj legitimno prenosi prosjek realnih dijelova faze. Interpolacija L2/L4 u 9/4 s θ=2/9:
\[
\|p+r²/3\|_{9/4}\le P_*\|v\|_{9/2}²,\quad P_*=(2/3)^{8/9}C_4^{2/9}=1.1480000073839\ldots
\]
Po Hölderu s 9/4,18,2, \(\|r^{3/2}\|_6\le3S\sqrt{D_m}/2,\ \|v\|_{9/2}²\le\|v\|_3\|v\|_9\), slijedi
\[
|J_3|\le P_*\|v\|_3\|v\|_9^{3/2}\sqrt{D_\parallel}
\le\frac{\|v\|_3}{R_*}D,\quad
\boxed{R_*=\frac{2\rho}{3SP_*}=4.99219981990384\ldots .}
\tag{P1}
\]
Provjerene sve konstante i predznaci. To daje strogi invariantni p3 bazen \(\|u_0\|_3<R_*\nu\). \(L_3'+(\nu-\|u_0\|_3/R_*)D\le0\), \(\int\|u\|_9³<∞\) iz Soboleva; enstrofijski Young/Gronwall i H1 nastavak dokazuju globalno za cijelu klasu. Ne treba monotoni Z. Prag 4.99ν konservativno siguran. Ovo je jači dovoljan p3 prag od ranijeg 1.1718ν u projektu; ne tvrdi se optimalnost niti povijesni rekord.

[Neovisni CORE audit](MIDDLE_CORE_P3_GRAM_JERK_INDEPENDENT_AUDIT.md) donosi zaseban izbor $\lambda=279/500$ u istom kvadratu i sigurnu marginu za $\mathcal Y\le4.99225\nu$, uz zamjenu $R_*$ s $R_\lambda$ i u (P2). U prilogu je i naknadna neovisna reprodukcija vremenskog Grama.

## 2. CORE PASS jačeg relativnog heat certifikata

Za bilo koji solenoidalni glatki V₀ i \(V=e^{\nu t\Delta}V_0,\ w=u-V\), točno \(\mathcal Q((V·\nabla)w)=\mathcal Q((w·\nabla)V)\) jer divergencije iste (zamjena indeksa), \(\mathcal Q=I-\Pi\). Relativni puni NS:
\[
\mathscr L_u w=-b_w+(2\mathcal Q-I)((w·\nabla)V)-\Pi c(V),\quad b_w=-\mathcal Q c(w),\ c(V)=V·\nabla V.
\]
Isto pressure decomposition, ne izbacivanje mješovitog tlaka. Dualna double-rotation \(\mathcal Q\) L³ vector norm ≤\(C_Q=12/\sqrt[3]{25}\) (H₃²=3, factor4, \(\mathbb E|\theta·v|³=|v|³/4\), \(\mathbb E|\phi·g|^{3/2}=|g|^{3/2}/(5/2)\)). Stoga s \(y=\|w\|_3,\ H'=(1+2C_Q)\|\nabla V\|_{\infty,op}\), \(f=\|\Pi c(V)\|_3\), (P1) daje
\[
\tfrac13(y³)'+(\nu-y/R_*)D(w)\le H'y³+fy² .
\]
Ako
\[
\boxed{\mathcal Y=e^{H(\infty)}(y(0)+\int_0^\infty e^{-H(t)} f(t)dt)<R_*\nu,}
\tag{P2}
\]
onda \(y\le\mathcal Y\), \(\int D(w)\le\mathcal Y³/[3(\nu-\mathcal Y/R_*)]\). Dokaz množenjem e^-3H i \(z=y_0+\int e^{-H}f\): RHS poslije uklanjanja H′ ≤z²z′. Bootstrap stroga. Toplinski V ima p3 diffusion i konačan L³L9 iz vlastite scalar/convex heat bilance; u=v+w zato ima finite L³L9, potpuno globalno. Ovaj test koristi samo zadane početne podatke, ne budući stvarni u. Obje A/B pokrivene u ovoj klasi. 

Iz PDF-a §5: \(M=\|V_0\|_3+\mathcal Y,\ B=\frac{3S²}{8}(\|V_0\|_3/\nu^{1/3}+\mathcal Y/\delta^{1/3})³,\delta=\nu-\mathcal Y/R_*\); \(\sup\|u\|_3≤M,\ \int\|u\|_9³≤B\). Kako je \(D_\parallel\le D/2\), izvorni signed tlak \(\int|J_3|\le\kappa\sqrt{D_T}\), pri \(\kappa=P_*M\sqrt{B/2}\) (faktor 1/√2, zapis korijena čitaj s B/2 pod korijenom). \(D_T=\int_0^T D(u)\), \(\nu D_T≤L_3(0)+\kappa\sqrt{D_T}\) daje točan finite apsolutni p3 i signed budget svih povrata. \(\sup_T\int(J_3-\theta\nu D)\le\min(\kappa R_D,\kappa²/(4\theta\nu))\), \(R_D=(\kappa+\sqrt{\kappa²+4\nu L_3(0)})/(2\nu)\). Nema spiralne potrošnje energije.

## 3. CORE PASS PDF trzaja i zajedničkog vremenskog Grama

\(X=\|\nabla u\|²,\ Y=\|\Delta u\|²\), H1 gronwall iz L³L9 daje \(X(T)+ν\int Y\le\mathcal Z=X_0e^{32SB/(27ν²)}\). Fourier Cauchy s težinom \(k²(\lambda²+k²)\) i \(\int dk/[k²(\lambda²+k²)]=2\pi²/\lambda\), optimum λ=√Y/X daje \(\|u\|_\infty²≤\sqrt{XY}/(2\pi)\). Dakle \(U=\int_0^\infty\|u\|_\infty²≤\sqrt{E_0\mathcal Z}/(2\pi\nu)\). Stvarni b L²_t: \(\int\|b\|²≤U\mathcal Z\). Gram s istim prethodnim \(\mathfrak F\ge 2(\beta-d)ν²X\) daje \(\int ν\|b\|²/\mathfrak F≤ U/[2(\beta-d)\nu]\). To je valjano za ovu već dokazanu klasu, ne univerzalni cap za hipotetski singularni rep.

\(\|\nabla u\|_4²≤3\|u\|_\infty\|\Delta u\|₂\) integracijom po dijelovima na \(\int|\nabla u|⁴\), \(\|\nabla c\|₂≤4\|u\|_\infty\sqrt Y\). S \(W=\|\nabla\Delta u\|²\), test daje \(Y'+νW≤16ν^{-1}\|u\|_\infty²Y\); globalni H2+action cap bez nove rezerve. Ovo NE troši rezervu ¾D₃, nego standardni higher regularity korak nakon dokazanog H1 nastavka za klasu. \(\nabla u_t\in L²_t L²_x,\ A_0=\sup\|u\|_\infty,\ A_1=\sup\|\nabla u\|_3<∞\). Iz punog \(b=-Q c\):
\[
\|b_t\|₂≤(A_0+SA_1)\|\nabla u_t\|₂,\quad
\|u·\nabla b\|₂≤A_0\|\nabla c\|₂,\quad
\|\Delta b\|₂≤(A_0+3SA_1)\sqrt W .
\]
Odmah \(\mathscr L b\in L²_tL²\). Time za svaki fiksni terminal T, \(\int_0^T (|C_\Psi'|+|C_\Psi''|)\le C_\Psi(u_0,V_0,\nu)\) uniformno po T za p≥3 entropije s navedenim derivative growth: \(\int\|u\|_4^4≤S²M² E_0/ν,\ \int\|D\Psi(Ku)\|₂²≤C(A_0)\int\|u\|_4^4\), K kontrakcije. Jerk identity iz maina zadržava sve komutatore. Stoga za fiksni terminal T broj odvojenih prelaza C′ od +ε do −ε ili natrag je konačan (varijacija /2ε), **sitni nedostižno mali obrati ostaju mogući**. Ne tvrdi se zajednički broj svih mogućih terminala.

PDF (14) Gram vremenskih koeficijenata: \(B_t=-\sqrt{ν/\mathfrak F}b,\ T_t\lambda=\sqrt{\mathfrak F/ν}\sum\lambda_i A_i,\ g=T_t^*T_t,\ j=T_t^*B_t,\ \alpha=g^\dagger j\). Točno
\[
\int\|B_t\|²-I_E=\int\|B_t-T_t\alpha\|²+\inf_{\lambda\in E}\int(\lambda-\alpha)^Tg(\lambda-\alpha).
\]
Prvi je prostorni span loss, drugi nedostatak stvarnih vremenskih koeficijenata. Nema pretpostavke stalnog ranga. Odsijecanjem α na |α|≤N, pa polinomskom gustoćom u \(L²(\operatorname{tr}g\,dt)\), \(I_d\uparrow I_{\mathrm{loc}}\). Regularizirani gε i Poincaré na podintervalima daju h²/π² term iz PDF-a uz \(\alpha_\epsilon'\); j′ uključuje stvarni C″ i g′. Ovo ne jamči uniforman rate kroz singularne rekorde ili da prostorni span kompletan. 
PDF §9 **prijavljeni**, neovisno NE ponovljeni numerički rezultati: t=0 99.63153% (slaže se s našim); vremenski konstantni ponderirani Gram samo 36.511%, s četiri degree time sondi 86.004%, prilagođeno 90.023%; time-local midpoint oko99.270%. To ilustrira zašto snapshot nije globalni dokaz. Svi PDF analitički čvorovi provjereni, numerički izvori označeni kao supplied, ne vlastita reprodukcija.

PDF §8 dugi azimutalni Gauss \(V_0=A(-y,x,0)e^{-x²-y²-z²/L²}\), a=1+4νt,b=1+4νt/L², \(F=Aa^{-2}b^{-1/2}e^{-r²/a-z²/(L²b)}\). Provjeren \(c(V)=\nabla(a F²/4)-e_3\partial_z(aF²/4)\), \(\|\partial_z(aF²/4)\|_3³=\pi A^6/[216a^8 L²b^4]\), integracija ≤\(\pi^{1/3}A²/(40νL^{2/3})\). Cylindrična operatorna norma ≤\(Aa^{-2}b^{-1/2}\) iz \(e^{-X-Y}\max(1,\sqrt{(1-2X)^2+4XYa/(L²b)})≤1\). Zato H∞≤(1+2CQ)η/4, A=ην. Tablica ponovno izračunata: η=2,L=125,δw=.01 daje lower L³/ν 6.486295, Y/ν 3.985181; η=2,L=1000,δw=.03 12.96259 i 3.74292; η=1,L=4e6,δw=.4 102.72226 i 3.99762; η=10,L=1e18,δw=0 6.496295e6 i .185736. Sve Y<R*. **DOKAZANO** te izričite kugle, proizvoljni solenoidalni H^s poremećaji unutar navedenog L³ radijusa.

## 4. Nove klase kombiniranjem PDF-a i naše opće heat-reference klase

### 4a. Arbitrary fixed amplitude izdužena gotovo usmjerena klasa

U [G2](MIDDLE_CORE_HEAT_REFERENCE_OVERLAP_PRESSURE_AND_JERK.md) bilo koji fiksni Schwartz \(\Psi(z,y)\), \(F=\div_y\Psi,\ G=-\partial_z\Psi\), \(u_0^\varepsilon=A(F(\varepsilon x_1,y),\varepsilon G(\varepsilon x_1,y))\) s **proizvoljno velikim, fiksnim A** (više ne treba A→0). Heat \(V\) ima isti oblik. Za \(c(V)\), zbog glavnog smjera, svaki član ima najmanje jedan ε i dva heat faktora:
\[
\int_0^\infty\|\Pi c(V)\|_3dt\lesssim_\Psi (1+C_Q) A²\varepsilon^{2/3}/\nu.
\]
Dokaz: fizički L3 Jacobian ε^-1/3, a nelinearnost nosi ε. Transverse heat L¹→L6 decay t^-5/6 (i derivacije, slow heat kontrakcija), produkt t^-5/3 integrabilan. 

\(\int_0^\infty\|\nabla V\|_\infty dt\lesssim_\Psi A/\nu\) jednoliko ε. Sve komponente s transverse derivacijom daju t^-3/2 ili bolje; iz F=div_yΨ i slow derivacija F ima transverse derivative. Jedini \(\partial_1 V_\perp\) ima ε² i 2D heat decay t^-1 uz dodatni slow factor (1+νε²t)^-1/2 iz Schwartz L1 smjera, tako da ε²∫(1+νt)^-1(1+νε²t)^-1/2 dt≤C/ν (split t~ε^-2/ν). Ovdje se zadržava i treća komponenta, nije umjetno 2D.

Iz (P2) \(\mathcal Y\lesssim e^{C_\Psi A/\nu}A²\varepsilon^{2/3}/\nu\to0\) za fiksni A. Mali nenulti w0 također dopušten uz margin (radijus L³ kugle ovisi o stvarnom H, ne o velikoj ukupnoj L³ normi). \(\|u_0^\varepsilon\|_3\gtrsim A\varepsilon^{-1/3}\to∞\). Dokaz pokriva proizvoljne fiksne transverse/slow 3D potencijale, višerazinsko preklapanje, proizvoljno velike fiksne lokalne amplitude uz dovoljan slow parametar. PDF dugi swirl je zasebna konkrenta klasa s centripetalnim pressure cancellation, ne isti f.

### 4b. Proizvoljan preklapajući Fourierov uzorak G5, jači exponent

Za G5 heat frequency-gap class, \(\int\|\nabla V\|_\infty\lesssim a/\nu\) i \(\int\|\Pi c(V)\|_3\lesssim a²\varepsilon^{-1}/\nu\) iz \(\|V\|_\infty\|\nabla V\|_3\) i fixed annulus exponential heat. Stoga s \(a=\nu A\varepsilon^\alpha\) dovoljno je \(1/2<\alpha<1\) (ili α=1/2 i dovoljno mali fiksni A), umjesto ranijeg >2/3. L³ može rasti do reda ε^-1/2. U ovoj klasi mikroskopski uzorak može imati proizvoljnu konačnu 3D geometriju, ali ukupna lokalna amplituda u danim jedinicama i heat source još su kompatibilni s uvjetom. Nema univerzalnog pokrova.

## 5. NOVA KLASA ISTE SKALE: preklapajući helicitetski paketi s proizvoljnim lokalnim amplitudama

Povezano s poznatim velikim bliskim Beltrami podacima, npr. [Lei–Lin–Zhou](https://arxiv.org/abs/1505.00142) i [localization of Beltrami fields](https://www.sciencedirect.com/science/article/pii/S0022123624002982); ne tvrdimo da je koncept nov. Ovdje je izravni p3 certifikat i signed Eulerian moment/jerk posljedica.

Fiksni K>0, konačan skup različitih carrierova \(\pm k_i=\pm K e_i\), e_i proizvoljni smjerovi, pozitivno helicitetsko \(h_i\) s \(i k_i\times h_i=K h_i,\ k_i\cdot h_i=0\). Uzmimo nenulte realne Schwartz ovojnice χ_i s kompaktnom Fourier potporom, skalirane **duž vlastitog carrierovog smjera**: \(\chi_i(\varepsilon y_i,\varepsilon² z_i)\), \(z_i=e_i\cdot x,y_i\perp e_i\). Svi paketi mogu imati centar x=0, amplituda A_i proizvoljna fiksna. 
\[
u_0^\varepsilon=2\operatorname{Re}\sum_i A_i\mathcal P_+[\chi_i(\varepsilon y_i,\varepsilon² z_i)h_i e^{ik_i\cdot x}],
\quad \mathcal P_+(\xi)=\tfrac12[\Pi(\xi)+i\xi\times/|\xi|].
\tag{B1}
\]
Konstrukcija legalna R³ Schwartz/solenoidalna, pozitivni helicity eigen na svakoj frekvenciji (konjugirani −k također istog helicity znaka). Vrijedi stvarna Fourier potpora \(|\,|\xi|-K|\lesssim_K\varepsilon²\) jer tangencijalni pomak Oε i radijalni Oε². Nije promjena povijesti istog u; svi paketi zajedno definiraju jedan novi u₀.

Heat \(V=e^{\nu tΔ}u_0^\varepsilon\) čuva potporu i \(\mathcal P_+\). U reskaliranim koordinatama svakog paketa simbol \((|\xi|-K)/\varepsilon²\) je uniformly smooth na fiksnoj kompaktnoj \(\eta\) potpori (Taylor u tangencijalnom/radijalnom smjeru, K>0), kao i helical projection. Derivacije heat multiplikatora daju polynomial t puta \(e^{-cνK²t}\), što se apsorbira u slabiji eksponent. Fourier inverse reskaliranog bumpa ima uniformne Schwartz norme. Fizikalni volumen je ε^-4 (dvije tangencijalne, jedna radijalna). Za p≥1:
\[
\|V\|_{W^{k,p}}\lesssim A\varepsilon^{-4/p} e^{-cνK²t},\quad
\|\curl V-KV\|_{W^{k,p}}\lesssim A\varepsilon^{2-4/p}e^{-cνK²t},
\quad A=\sum_i |A_i|.
\]
Isto u L∞ (izravno Fourier L1). Zajednički **svi cross članovi iste eigen vrijednosti** nestaju iz projiciranog rada:
\[
c(V)=\nabla(|V|²/2)-V\times\curl V,\quad
\Pi c(V)=-\Pi[V\times(\curl V-KV)] .
\]
Ovo je puna, zajednička reakcija svih preklapajućih smjerova, ne svaka zona zasebno. Stoga H∞≤C A/ν, \(\int\|\Pi c(V)\|_3≤C A²\varepsilon^{2/3}/ν\). Za svaki fiksni A proizvoljno velik, \(\mathcal Y≤C e^{CA/\nu} A²\varepsilon^{2/3}/ν\to0\). Iz (P2) **globalna regularnost svih dovoljno uskih takvih R³ paketa**, dopušten mali solenoidalni perturbacijski L³ dodatak. 

Ukupni početni L³ ide u beskonačnost kao ε^-4/3: bar jedan nenulti carrier par izoliramo fiksnim smooth Fourier multiplikatorom (L3 bounded), disjoint carrier neighborhoods. U vlastitoj omotnici leading realni kružno polarizirani val ima konstantnu nenultu magnitudu, \(\mathcal P_+\) korekcija Oε u reskaliranom L3 u odnosu na leading. Odatle \(\|u_0^\varepsilon\|_3\gtrsim \varepsilon^{-4/3}\) za bar jednu nenultu A_i. U fizičkom središtu se mogu istodobno preklapati svi carrier smjerovi iste frekvencije s velikim lokalnim amplitudama (ne odvojeni po skali, niti samo paralelni smjerovi). Ne može se zaključiti da proizvoljne različite frekvencije ili oba helicity znaka imaju isto poništenje.

## 6. Trzaj/jojo u istoj helicitetskoj klasi: jaki tlak nije isto što i jaki aktivni rad

U (B1), zapiši \(\delta_v=\curl V-KV\). Na fiksnom T i k, \(\Pi c(V)\) W^{k,∞} O(ε²) jer Fourier L1 proizvoda V×δ_v O(ε²) i Π multiplikator symbol bounded, uključujući blizu nule. W^{k,p}, p>1 (ovdje koristimo p≥3), iz \(\Pi\) boundedness i gornjih scale bounds daje O(ε^{2-4/p}). Isti time derivatives iz heat. \(w=u-V\) s w₀=0:
\[
w_t-\nuΔw=-\Pi c(V)-\Pi\div(V⊗w+w⊗V+w⊗w).
\]
Na fiksnom T, A fiksno (ne mora biti malo), Oseen kernel t^-1/2 i Volterra bootstrap na dovoljno kratkim podintervalima daju \(\|w\|_{W^{k,\infty}}\le C_{A,T,k}\varepsilon²,\ \|w\|_{W^{k,p}}\le C_{A,T,k,p}\varepsilon^{2-4/p}\). Može se iterirati po konačnom broju malih prozora za given A,T, zbog O(ε²) izvora i malolokalnog w. \(\partial_t w\) s dva viša glatka izvoda također mali. Regularnost već dokazana P2, ne koristi se ovaj finite estimate za kružni global proof.

Stvarni \(\delta_u=\curl u-Ku\) zato mali u istim normama. Po punoj NS, \(b[u]=-\nabla e_u + Q(u×\delta_u)\), \(e_u=|u|²/2\). **Bernoullijeva gradijentna komponenta može biti velika**. Ali za svaku radial Eulerian entropiju \(p\ge3,\ q_p(u)=|u|^{p-2}u\), \(\int q_p·\nabla e_u=0\) po div u=0. Dakle stvarni potpisani Eulerian pressure rad
\[
J_p=-\langle q_p(u),b\rangle=-\langle q_p(u),b+\nabla e_u\rangle .
\]
\(\|b+\nabla e_u\|_{W^{k,p}}=O_{A,T}(\varepsilon^{2-4/p})\) iz Q Lp i δ_u. Vremenski izvod isto jer \(Q(u_t×\delta_u+u×\delta_{u,t})\), bez izbacivanja stvarnog pressure regeneration. Materijalni \((D_t-\nuΔ)(b+\nabla e_u)\) isti red u Lp iz Wp kontrola. Za fiksni T, \(\|u\|_p\asymp_{A,T}\varepsilon^{-4/p}\) iz dominantne carrier envelope i malog w. Stoga
\[
\frac{|J_p|+|J_p'|}{\int |u|^p/p}\lesssim_{A,T,p}\varepsilon².
\tag{B2}
\]
Ovo je dokazivo mala **aktivna signed tlačna snaga i njezina vremenska promjena** čak s velikim raw pressure/velikom lokalnom amplitudom. Ovdje p≥3, fiksni T; ne tvrdi se da su viscous ukupni Eulerian momenti constant, niti da \(J_p'\) ima uvijek isti znak.

Posebno **ne prenosi automatski (B2) na pojedinačni terminalni \(C_p'\)**: nakon stvarnog passive K, Bernoullijev gradijent ne mora poništiti u terminalnom sparivanju. Terminalni coarsened i relative rad mogu biti veliki s međusobnim poništavanjem. Njih treba zadržati **zajedno** u ranijem Schur/Gram mehanizmu. To je upravo korisnikova poanta cjelovite fizike i jojo/trzaja, a najjača mogućnost za daljnje zaoštravanje.

## 7. Status

CORE audit PDF-a (3)-(16) analitički PASS s gore eksplicitnim konstantama i derivacijama. Numerika PDF-a nije neovisno reproducirana (prijavljeni podaci, sačuvani). **DOKAZANO** dodatno 4a,4b,B1: arbitrarily large L³, arbitrary fixed amplitudes u izduženoj i jednakohelicitetskoj istoj carrier skali; stvarni puni NS, ne superpozicija kao rješenje. **DOKAZANO** finite-window (B2) signed Eulerian pressure/jerk suppression, ne univerzalna monotonicity ni terminalni predznak. **OPEN** svi veliki nehelicitetski/nerazrijeđeni lokalni overlaps, stvarni globalni Gram cap i opći A/B. ¾D₃ netaknuto.
