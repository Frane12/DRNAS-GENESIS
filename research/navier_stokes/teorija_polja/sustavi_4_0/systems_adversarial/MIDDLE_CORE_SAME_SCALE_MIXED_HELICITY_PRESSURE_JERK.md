# CORE: ista skala, dva jaka heliciteta, zajednički tlak i materijalni trzaj

31.12.2026. Nastavak [oštre p3/heat klase](MIDDLE_CORE_SHARP_P3_PDF_AUDIT_AND_SAME_SCALE_HELICAL_CLASS.md), istog pressure/Gram programa. FIZIKA FIRST. Puni neforsirani 3DNS na R³, ν>0. ¾D₃ netaknuto. **GLOBAL REGULARITY za proizvoljne početne podatke OPEN.**

## 1. DOKAZANO: ne mora biti jedan znak heliciteta

Pišemo \(x=(x_h,z)\in\mathbb R^2\times\mathbb R\), \(J(a,b)=(-b,a)\), \(\mathcal Q=I-\Pi\). Uzmi proizvoljnu konačnu familiju različitih carrier parova \(\pm k_i\) u istoj ravnini, \(|k_i|=K>0\). Smjerovi nisu nužno paralelni. U ravnini neka \(e_i=k_i/K\), \(d_i=Je_i\). Realne Schwartzove ovojnice \(\chi_i\) imaju kompaktnu Fourierovu potporu. Definiramo za ε>0
\[
\psi_0^\varepsilon(x)=2\Re\sum_i a_i\chi_i(\varepsilon^2 x_h\cdot e_i,\varepsilon x_h\cdot d_i,\varepsilon^2 z)e^{ik_i\cdot x_h},\qquad
u_0^\varepsilon=\Pi W_0,\quad W_0=(J\nabla_h\psi_0^\varepsilon,\beta K\psi_0^\varepsilon).
\tag{M1}
\]
Svi \(a_i\) mogu biti proizvoljne fiksne kompleksne amplitude. Središta se mogu poklapati. β je jedna proizvoljna fiksna realna vrijednost, zajednička neparalelnim carrierovima. Ovo je legalno trodimenzionalno Schwartz polje (Π glatka na svakom carrier packetu, odvojenom od nule); ovisnost o svim koordinatama nije isključena. Projekcija je nužna jer \(\div W_0=\beta K\partial_z\psi_0\).

Za idealni ravninski monochromaticije ψ s \(\Delta_h\psi=-K^2\psi,\partial_z\psi=0\),
\[
h^+=(J\nabla_h\psi,-K\psi),\quad h^-=(J\nabla_h\psi,K\psi),\quad
\curl h^\pm=\pm K h^\pm,\quad
W=\tfrac{1-\beta}{2}h^++\tfrac{1+\beta}{2}h^- .
\]
Za β≠±1 oba znaka mogu biti jaka, npr. β=0 daje jednake udjele, β=1/2 udjele 1/10 i 9/10 u energiji. Kod (M1) ovo je vodeća polarizacija stvarnih helicitetskih projekcija: na reskaliranim nosačima simboli glatko konvergiraju idealnim projekcijama na svakoj frekvenciji; relativne korekcije O(ε) u L² i stvarni udjeli energije konvergiraju \((1-\beta)^2/[2(1+\beta^2)]\) i \((1+\beta)^2/[2(1+\beta^2)]\). To nije mala manjinska helicitetska perturbacija.

## 2. Egzaktno zajedničko poništenje, ne zasebno savršeni vrtlozi

Neka \(\psi=e^{\nu t\Delta}\psi_0,\ W=(J\nabla_h\psi,\beta K\psi),\ V=\Pi W=e^{\nu t\Delta}u_0^\varepsilon\), \(c(v)=(v\cdot\nabla)v\). Označimo \(d=(\Delta_h+K^2)\psi,\ q=(|\nabla_h\psi|^2+K^2\psi^2)/2\). Iz ravninskog identiteta \( (J\nabla_h\psi\cdot\nabla_h)J\nabla_h\psi=\nabla_h|\nabla_h\psi|^2/2-\Delta_h\psi\,\nabla_h\psi\) i \(J\nabla_h\psi\cdot\nabla_h\psi=0\) slijedi **bez aproksimacije**:
\[
c(W)=\nabla q+
\begin{pmatrix}
-d\,\nabla_h\psi+\beta K\psi\,\partial_z(J\nabla_h\psi)\\
\beta^2K^2\psi\,\partial_z\psi-\partial_z q
\end{pmatrix}.
\tag{M2}
\]
Sva križanja carrierova uračunata su u jednu ψ, jedan q. Svaki član ostatka nosi ili stvarni shell defect d ili vertikalnu derivaciju. Veliki idealni međudjelujući član ide u jedan puni tlak, ne pojavljuje se u projiciranoj nelinearnoj proizvodnji. U idealnom limitu \(h^+\times h^-\) je gradijent (\(2K\psi\nabla_h\psi\)); miješana helicity sama po sebi nije prepreka. (M2) vrijedi i kad paketi imaju različite ovojnice.

U svakom carrieru Fourierov pomak je O(ε²) radijalno, O(ε) tangencijalno u ravnini, O(ε²) normalno na ravninu. Stoga volumen ovojnice O(ε^-5), \(d\) ima simbol O(ε²), \(\partial_z\) O(ε²), te \(\mathcal Q W=\nabla\Delta^{-1}(\beta K\partial_z\psi)\) također O(ε²) na nosačima. Precizno: u fiksnim reskaliranim koordinatama \(\xi=k_i+\varepsilon^2\eta_1e_i+\varepsilon\eta_2d_i+\varepsilon^2\eta_3 e_z\), podijeljeni simboli d/ε², ∂z/ε² i QW/ε² jednoliko su glatki na kompaktnim nosačima. Heat množenje daje polynomial \(\nu t\) puta \(e^{-c\nu K^2t}\), apsorbiran u manji c; inverse Fourier uniformno Schwartz. Za svaki fiksni k i 1≤p≤∞, A=sum |a_i|, sa C ovisnim o K,β,χ,k,p:
\[
\|W\|_{W^{k,p}}+\|V\|_{W^{k,p}}\le CA\varepsilon^{-5/p}e^{-c\nu K^2t},\quad
\|d\|_{W^{k,p}}+\|\partial_z\psi\|_{W^{k,p}}+\|V-W\|_{W^{k,p}}\le CA\varepsilon^{2-5/p}e^{-c\nu K^2t}.
\tag{M3}
\]
Za 1<p<∞ Leray boundedness i product estimate u (M2), zajedno s ostatkom \(c(V)-c(W)\), daju
\[
\|\Pi c(V)\|_{W^{k,p}}+\|b[V]+\nabla q\|_{W^{k,p}}
\le CA^2\varepsilon^{2-5/p}e^{-c\nu K^2t},\qquad b[V]=-\mathcal Q c(V).
\tag{M4}
\]
Ovdje u prvom članu nestaje čitav ∇q, a u drugom ostaje sa suprotnim predznakom; ne uklanjamo tlak iz stvarne jednadžbe. L∞ analogue za projicirani ostatak preko Fourier L¹ (Π bounded symbol) i (M2)–(M3), ne preko nepostojećeg općeg Π:L∞→L∞.

## 3. DOKAZANO: globalna regularnost novih legalnih R³ klasa

Koristi već auditirani P2, \(R_*=4.9921998199\ldots\), \(f(t)=\|\Pi c(V)\|_3,\ H'=(1+2C_Q)\|\nabla V\|_{\infty,op}\), \(C_Q=12/\sqrt[3]{25}\). Iz M3–M4
\[
 H_\infty\le C A/\nu,\quad
 \int_0^\infty f(t)dt\le C A^2\varepsilon^{1/3}/\nu,\quad
 \mathcal Y=e^{H_\infty}\left(\|u_0-V_0\|_3+\int_0^\infty e^{-H}f\right).
\]
Za svaki fiksni A, koliko god bio velik, dovoljno mali ε daje \(\mathcal Y<R_*\nu\). Time P2 dokazuje globalni puni NS za (M1) i za svaku solenoidalnu H^s perturbaciju s \(s>5/2\) i stvarnom L³ razlikom unutar preostale stroge margine. Nikakav uvjet na znak heliciteta perturbacije. Ovo je cijela početna klasa, ne dokaz za jedan presjek ili umjetno 2D-reducirani u.

Izoliranjem nenultog carrier para smooth Fourier multiplikatorom dobivamo \(\|u_0^\varepsilon\|_3\gtrsim |a_i|\varepsilon^{-5/3}\); u reskaliranoj ovojnici vodeći val ima nenultu horizontalnu sinusnu komponentu, periodičko usrednjavanje \(|\sin|^3\) daje pozitivan limit, corrections O(ε). \(\|u_0^\varepsilon\|_3\to\infty\) bez smanjivanja lokalne amplitude. **Oba jaka heliciteta, više neparalelnih carrier smjerova, ista mikroskopska frekvencija, zajednički centar, stvarno 3D polje.** Uslov je zajednička vodeća ravninska veza, ne proizvoljno miješanje. A/B za proširenu klasu isključeni P2 (nastavkom punog rješenja), ne za cijeli prostor inicijalnih podataka.

Prethodni svjetski kontekst: [Chemin–Gallagher](https://arxiv.org/abs/0710.5408), [Chemin–Gallagher nonlinear smallness](https://arxiv.org/abs/math/0508374), [Waleffe helical decomposition](https://ntrs.nasa.gov/citations/19920038608). Ne tvrdi se prvenstvo konstrukcije globalnih velikih podataka; ovdje eksplicitno spajamo geometrijski uvjet sa DRNAS P2 i zajedničkim pressure/jerk kriterijem.

## 4. DOKAZANO: puni tlak i njegov materijalni trzaj nisu dovoljni sami za signed rast

**Potpuni točni periodički kontratest**, bez Galerkin truncation (ovo nije R³ finite-energy kandidat). Na T³, početno
\[
u_h=A(\sin y,-\sin x),\quad \theta=A(\beta_1\cos x+\beta_2\cos y),\quad u=(u_h,\theta).
\]
Horizontalno za **svako** β1,β2 i sve t: \(u_h(t)=Ae^{-\nu t}(\sin y,-\sin x)\). Vertikalno θ slijedi puni advection–diffusion \(\theta_t+u_h(t)\cdot\nabla_h\theta=\nu\Delta_h\theta\). Globalno glatko periodički. Puna incompressibility, sve komponente; nema forcinga. Tlak
\[
p(t)=-A^2e^{-2\nu t}\cos x\cos y,\quad b=\nabla p,
\]
**identičan kroz cijelu stvarnu putanju** za sve β1,β2. Budući da ∂z b=0 i \(\Delta b=-2b,\ b_t=-2\nu b\), isti je i \(\mathscr L b=(\partial_t+u\cdot\nabla-\nu\Delta)b=u_h(t)\cdot\nabla_h b\). Primjer x=y=π/4, t=0: \(\mathscr L b=A^3(1,-1,0)/\sqrt2\); nije nula. Sve je izvedeno iz pune jednadžbe, tlak se ne propisuje neovisno.

U idealnom zajedničkom slučaju β1=β2 imamo \(\Pi c=0\), θ također čisti heat, za svaki Eulerian moment \(L_p=\int |u|^p/p\) stvarni potpisani tlačni rad \(J_p=-\langle |u|^{p-2}u,b\rangle=0\) i \(J_p'=0\). Nema jojo rasta (ukupni moment strogo pada zbog ν), **iako raw pressure i material pressure jerk nisu nula**.

Za β1≠β2, u početnom trenutku \(f=\Pi c=(0,0,g)\), \(g=A^2(\beta_2-\beta_1)\sin x\sin y\). Uz normalizirani cell average, \(J_4=-\langle |u|²u,f\rangle\) (točno jer \(\int |u|² u\cdot c=0\) i \(b=-Q c\)). \(J_4(0)=0\) po paritetu. Diferenciraj puni PDE: ista početna Laplace eigen skala ⇒ \(f_t=-2\nu f-(0,0,u_h\cdot\nabla_h g)\). U q4_t difuzijski dio −3νq4; sva linearna davanja nestaju u J4′ zbog J4(0)=0. Integracijom po dijelovima na horizontalnom advectoru:
\[
J_4'(0)=\langle (2\theta^2+|u|^2)g^2+|u|^2\theta\,u_h\cdot\nabla_h g\rangle
=-\langle\theta g\,u_h\cdot\nabla_h |u_h|^2\rangle
=\boxed{A^6(\beta_2-\beta_1)^2/8}.
\tag{M5}
\]
Posljednji korak koristi \(u_h\cdot\nabla_h|u_h|²=2A³\sin x\sin y(\cos x-\cos y)\), cell averages \(\langle\sin²x\cos²x\rangle=1/8,\langle\sin²y\rangle=1/2\), križni nula. Npr. A=3, β1=1/2, β2=-1/2: J4′=91.125, a β1=β2=1/2 daje 0. Unatoč identičnom punom tlaku, Hessianu, \(\mathscr L b\) i p_t, signed moment odgovor različit. Nije kontraprimjer globalnosti; kontra tvrdnji da sami p/jerk bez cijelog velocity-response Grama određuju rast. Pozitivan J4′ nije automatski pozitivan ukupni L4′ ili enstrofija.

## 5. Veza s istim Gramom, jojo i stvarna 3D putanja

Za *bilo koji* puni glatki NS i Eulerian radial p≥3, konvektivni moment je neutralan:
\[
\langle q_p(u),c(u)\rangle=0,\quad q_p=|u|^{p-2}u,\quad
J_p=-\langle q_p,b\rangle=-\langle q_p,\Pi c(u)\rangle.
\tag{M6}
\]
To nije brisanje tlačnog kanala. Upravo ista kontrakcija s punim odgovorom mora biti u zajedničkom Gram x/j, a ne samostalni norm pressure/test. (M5) pokazuje zašto tlak i jerk bez receiver orientation ne mogu jamčiti predznak.

Za (M1) bez dodatne perturbacije, na svakom fiksnom T, \(w=u-V\) rješava puni projected difference \(w_t-\nu\Delta w=-\Pi c(V)-\Pi\div(V\otimes w+w\otimes V+w\otimes w)\). Oseen \(t^{-1/2}\) kernel estimate u W^{k,p}, W^{k,∞}, M4 i uniformne glatke L∞ norme V: na dovoljno malim podintervalima (ovisno o A,ν,k,T, ne ε) Volterra bootstrap, zatim konačan broj ponavljanja daje \(w=O(\varepsilon^2)\) u W^{k,∞}, \(w=O(\varepsilon^{2-5/p})\) u W^{k,p}; ∂tw isti red uz dva viša glatka izvoda i parabolic smoothing. Ovo je nakon P2 globalnosti, ne kružni dokaz. Zajedno s M4 to daje \(\Pi c(u),\partial_t\Pi c(u)=O_{T,k,p}(\varepsilon^{2-5/p})\) u W^{k,p} na fiksnom T. I \(b[u]+\nabla q\) i \(\mathscr L_u(b[u]+\nabla q)\) isti red u Lp. q je stvarni heat-reference q iz M2; raw b i ℒb mogu biti veliki.

Iz M6 i \(\|u\|_p,\|u_t\|_p=O(\varepsilon^{-5/p})\), \(\|u\|_p\gtrsim_{T}\varepsilon^{-5/p}\) na fiksnom T, Hölder s p/(p−1),p:
\[
\boxed{(|J_p|+|J_p'|)/L_p\le C_{T,p}\varepsilon^2 .}
\tag{M7}
\]
Ova mala aktivna signed veza je na punoj putanji iz legalnog 3D početnog polja. Nije nužno mala lokalna tlačna snaga. M7 ne određuje univerzalni znak Jp′, ne tvrdi uniformni bound T→∞, ne prenosi se automatski na veliku dodanu perturbaciju ili jedan terminalni C_p′. Coarse i relative term zadržati **zajedno** jer tamo heat/transport test ne mora poništiti ∇q. P2 daje konačan apsolutni p3 budget/varijaciju fiksnog terminala iz prethodnog izvoda za cijelu certificiranu klasu.

## 6. NEMESIS — puna početna Fourierova derivacija (periodički diagnostic)

[Reproducibilni JS](same_scale_mixed_helicity/reproduce.js), [svi podaci](same_scale_mixed_helicity/results.json). Dva carrier smjera s omotnicama \(\psi_i=A\cos x_i\cos(\varepsilon x_{3-i})\cos(\varepsilon^2z)\), \(\theta=\beta_1\psi_1+\beta_2\psi_2\), \(u=\Pi(J\nabla_h(\psi_1+\psi_2),\theta)\). A=3,ν=1, box side \(2\pi m^2,\varepsilon=1/m\). Svih 16 početnih Fourierovih modova, sva nelinearna sparivanja do točnog potrebnog konačnog nosača (bez truncation). Izračunati puni u_t, c_t, p_t, \(\mathscr L b\), signed J4 i J4′ iz oba neovisna oblika M6 i pressure. Norme su RMS (cell average). Ovo je početni derivative test, **nije kontinuirana 3D vremenska simulacija**, nije R³ globalni dokaz.

| ε | \(\|\Pi c\|_2\) β=(.5,.5) | \(\|\Pi c\|_2\) β=(.5,−.5) | \(\|b\|_2\) zajednički β | \(J_4'\) zajednički β | \(J_4'\) različiti β |
|--:|--:|--:|--:|--:|--:|
| .5 | .50167912 | 1.47340633 | 2.66086474 | −1.29773991 | −3.46239557 |
| .25 | .11255534 | 1.38195502 | 2.13011367 | −.04080379 | +4.50804384 |
| .125 | .02681439 | 1.37804973 | 1.99416423 | −.00206822 | +5.18344898 |
| .0625 | .00661971 | 1.37785049 | 1.95997073 | −.00012551 | +5.30354337 |
| .03125 | .00164969 | 1.37783875 | 1.95141126 | −.00000780 | +5.33059948 |

Na posljednjem redu raw b=1.95141126 naspram 1.95141188, raw \(\mathscr L b\)=4.62709514 naspram 4.62709717, ali J4′ je praktički ugašen ili +5.3306. J4(0)=0 po simetriji svih deset slučajeva. M6 derivative identity max residual <1e−13, div<7e−18, energy cross term =0. Sačuvan negativni coarse ε=.5 kontratest različite β, ne postuliramo pozitivni predznak svuda. Nema kalibriranja budućim podacima.

## 7. Registar / sljedeća stvarna rupa

* **DOKAZANO:** M1–M4 zatvaraju snažnu miješanu helicitetsku istoskalnu ravninsku leading klasu s punim 3D perturbacijama; M5 egzaktni periodic pressure-jerk kontratest; M6–M7 puna Eulerian signed veza u certificiranoj obitelji.
* **NUMERIČKI:** 10 potpunih početnih Fourierovih kontrola, bez numeričke integracije vremena; neovisni pressure vs projected derivative.
* **OPEN:** različiti leading omjeri β na neparalelnim carrierovima izvan idućih certifikata, proizvoljni nekomplanarni carrierovi oba znaka i jaki projicirani cross-source. Ne proglasiti ih singularnima: periodic test M5 je globalno regularan i pritom ima J4′>0. Niti zajednički pressure Gram action cap, niti opća A/B regularnost nisu riješeni. Sljedeća meta je dokaziv signed **vremenski** odgovor jakih heterochiral cross-sourceova (prirodna 2D3C advekcija vertikalne komponente kao referentna dinamika, ne samo heat), kroz stvarne jojo povratke i s istom — ne dvostrukom — viskoznom cijenom. ¾D₃ netaknuto.
