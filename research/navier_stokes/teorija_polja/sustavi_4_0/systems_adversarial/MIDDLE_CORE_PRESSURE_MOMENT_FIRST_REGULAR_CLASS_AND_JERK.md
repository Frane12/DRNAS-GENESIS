# DRNAS — Prva klasa zatvorena zajedničkim p3/p4 tlačnim računom; jojo i trzaj svih momenata

31.12.2026. **Prva ovdje definirana klasa: DOKAZANO GLOBALNO REGULARNA. Opća regularnost: OPEN.** ¾D₃ netaknuto. Nastavak [svih terminalnih momenata](MIDDLE_CORE_TERMINAL_MOMENT_FAMILY_PRESSURE.md), [zajedničkog tlačnog Grama](MIDDLE_CORE_TERMINAL_PASSIVE_JOINT_PRESSURE_GRAM.md) i [egzaktnog kvartičnog Codexova kvadrata](MIDDLE_CORE_PRESSURE_LOG_JOINT_WORK_AUDIT.md). User-directed priority: pressure moment mechanism, connect to yo-yo/trzaj before broadening unrelated routes.

## 1. Prva izričito definirana početna klasa na R³

Neka \(u_0\in H^s_\sigma(\mathbb R^3)\), \(s>5/2\) (posebno glatki brzo opadajući solenoidalni podatak), \(\nu>0\). Koristimo kanonski puni tlak \(b=\nabla p,\ p=\mathcal R_{ij}(u_i u_j)\), isti kao u svim prethodnim identitetima. Stavimo
\[
S=\frac{2^{2/3}}{\sqrt3\pi^{2/3}}\quad(\|f\|_6\le S\|\nabla f\|_2),\quad
d=269/300,\ \ell=219/6725,\ d\ell=73/2500.
\]
Sharp S je klasični [Talenti](https://doi.org/10.1007/BF02418013); ne tvrdi se da je naš opći smjer povijesno nov rezultat malih podataka. Definiramo klasu
\[
\boxed{\mathcal K_{34}(\nu)=\{u_0\in H^s_\sigma:\ \|u_0\|_3<2\nu\sqrt{d\ell}/S\},}
\quad 2\sqrt{d\ell}/S=0.79988699055\ldots .
\tag{K1}
\]
Konzervativni decimalni podrazred \(\|u_0\|_3\le0.7998\nu\) je uključen. Nema ograničenja broja vrtloga, oblika, posebne simetrije, Reynoldsovih geometrijskih parametara ni male početne enstrofije. Dokaz slijedi iz p3 i našeg egzaktnog p4 pressure-square na istoj putanji.

## 2. Puni kritični p=3 tlak — invariantan ulazni bazen

Neka \(r=|u|,\ L_3=\frac13\int r³,\ D_g=\int r|\nabla u|²,\ D_m=\int r|\nabla r|²,\ J_3=-\int r u\cdot b=\int p u\cdot\nabla r\). Oznake \(D_g,D_m\) ovdje su fizički L³ disipacijski momenti, **nisu** rezervirani D₃. Točno iz pune neforsirane NSE:
\[
L_3'+\nu(D_g+D_m)=J_3,\quad D_g\ge D_m.
\tag{K2}
\]
Na nulama r uzima se regularizacija, odnosno Soboljevljev chain rule; nema inverzne podjele. Transport se poništava, tlak je isti.

Rieszova projekcija: \(\|p\|_{9/4}\le P_{9/4}\|u\|_{9/2}²\). Može se uzeti potpuno eksplicitna konstanta
\[
P_p=4\,\cot²(\pi/(2p))(2p+1)^{-1/p},\quad p\ge2.
\]
Dokaz u R³: sa S² vjerojatnosnom mjerom, rotation formula \(R_i=\pm2\int\theta_i H_\theta d\sigma\). Dva Hilbertova operatora za \(\sum R_iR_j(u_i u_j)\) daju \(4\cot²(\pi/(2p))\iint \|(u\cdot\theta)(u\cdot\phi)\|_p d\sigma_\theta d\sigma_\phi\). Hölder u x, Jensen po kutovima i \(\int|\hat v\cdot\theta|^{2p}d\sigma=1/(2p+1)\) daju navedeni faktor. Klasična oštra Hilbertova Lp norma: [Grafakos, Best bounds](https://doi.org/10.4310/MRL.1997.v4.n4.a3). Ne pretpostavlja se oštrina novog pressure operator bounda. \(P_{9/4}=2.663071621866\ldots\). Čak krupnija egzaktna procjena \(P_{9/4}<32/9\) dovoljna je: \(\cot(2\pi/9)<4/3\), \((11/2)^{-4/9}<1/2\); prva npr. \(\tan x\ge x+x³/3>3/4\) za x=2π/9, druga \((11/2)^4>2^9\).

Hölder, interpolacija \(\|u\|_{9/2}²\le\|u\|_3\|u\|_9\), Sobolev za \(r^{3/2}\):
\[
|J_3|\le \|p\|_{9/4}\|u\|_9^{1/2}D_m^{1/2}
\le P_{9/4}\|u\|_3\|u\|_9^{3/2}\sqrt{D_m}
\le \tfrac32P_{9/4}S\|u\|_3D_m .
\]
Stoga za \(\|u\|_3<4\nu/(3P_{9/4}S)\) p3 norma ne raste (continuity/bootstrap na stvarnom glatkom prefiksu); stroga rezerva slijedi iz \(D_g+D_m\ge2D_m\). Taj prag je \(1.17182592503\ldots\nu\), veći od K1. Čak iz \(P_{9/4}<32/9\) izlazi \(4/(3P_{9/4}S)>3/(8S)>\sqrt{73}/(25S)\). Dakle (K1) je **invariantna** od početka, ne retroaktivna pretpostavka. Ako je \(u_0=0\) trivijalno.

## 3. Zajednički p4 PRESSURE-GRAM zatvara cijelu \(\mathcal K_{34}\)

Iz ranijeg neovisno auditiranog egzaktog Codexova kvadrata
\[
\Phi=L_4+4(\beta-d)\nu² Z,\quad L_4=\|u\|_4^4/4,\quad G=\|\nabla(|u|²/2)\|_2²,\quad \mathcal D\ge0
\]
\[
\Phi'+\nu\mathcal D
=\frac{\chi}{4d\nu}-d\nu\|v-r_*/(2d\nu)\|₂²-\ell\nu G
\]
u jačoj verziji s \(\chi_*,r_*\) (pisali smo \(\chi\) kao gornju, pa za točnu jednakost koristiti \(\chi_*\), \(r_*\); izvorna verzija vrijedi s \(\chi,r\)). Jasno \(\chi_*\le\chi\le \|u\|_6^6/4\) iz **istoga** tlačnog Grama. Sobolev za e=|u|²/2 i interpolacija L3/L12:
\[
\|u\|_{12}²=2\|e\|_6\le2S\sqrt G,\quad
\|u\|_6^6\le\|u\|_3²\|u\|_{12}^4\le4S²\|u\|_3²G.
\]
Zato \(\chi/(4d\nu)\le S²\|u\|_3²G/(4d\nu)\le\ell\nu G\) iz invariantne K1. Slijedi **\(\Phi'(t)\le0\)** i
\[
Z(t)\le\Phi(0)/[4(\beta-d)\nu²],\qquad \forall\, t<T_* .
\tag{K3}
\]
H¹ continuation kriterij za klasičnu lokalnu NS egzistenciju, uz običnu energiju, produžava glatko rješenje preko svakoga hipotetskog konačnog T_*. To isključuje i A i B u toj klasi. Nema numeričkog koraka ni D₃ trošenja. Samostalno A isključenje slijedi i iz novog (3) kritičnog terminalnog clocka: Markov L³ kontrakcija i (K2) drže \(C_3(a)\le L_3(u_0)\), u suprotnosti s linearnim rastom brojem rekorda na hipotetskom A.

**DOKAZANO globalna regularnost svih \(\mathcal K_{34}\).** To ilustrira opću metodu: p3 središnji/aktualni tlak drži kritičnu normu, p4 egzaktni Gram drži cijeli funkcional. Nije rješenje opće velike klase niti izjava o novosti poznate small-data regularnosti.

Klasa je beskonačna, obuhvaća proizvoljne amplitudno reducirane glatke oblike. Može imati **proizvoljno velik Z(0)**: za bilo koji nenulli \(U\in \mathcal K_{34}\) i λ>0, \(u_0^\lambda=\lambda U(\lambda x)\) čuva L³ normu, a Z(0) raste kao λ. Npr. curl Gaussova polja \(\nabla\times(e^{-|x|²} e_3)\) normaliziran na \(\nu/2\) u L³ (nenulti i potpuno 3D). Početni L³ prag kontrolira fizikalnu kritičnu veličinu, ne zabranjuje male skale.

**Širi izravni p3/Z certifikat.** \(\|u_0\|_3<4\nu/(3P_{9/4}S)\approx1.1718\nu\) daje p3 invariantnost. Klasično \(|P_Z|=|\langle (u\cdot\nabla)u,\Delta u\rangle|\le S\|u\|_3\|\Delta u\|²\), pa je Z nerastuća jer \(S\|u\|_3<\nu\) ( \(4/(3P_{9/4})<1\) ). To je zasebna šira klasa p3+enstrofija, ne tvrdnja da \(\Phi\) monotono pada na cijeloj široj klasi. Konzervativni prag <1.17ν. Nema konstituiranja nove rezerve.

**Dinamički certifikat velikih početnih normi (uvjetan, ne dokazana početna klasa).** Ako stvarna signed povijest \( \sup_{T<T_*}\int_0^T[J_3-\theta\nu(D_g+D_m)]dt<∞\) za neki \(0\le\theta<1\), (K2) plaća \(L_3\) i \(\int D_m\). Sobolev daje \(\int\|u\|_9³<∞\); iz \( |P_Z|\le C\|u\|_9 Z^{1/3}\|\Delta u\|^{4/3}\le(\nu/2)\|\Delta u\|²+C\nu^{-2}\|u\|_9³Z\) i Gronwalla slijedi nastavak. Točno traženo proširenje: iz stvarne fizike dokazati finite signed budžet za ostale klase, ne pretpostaviti ga kao rješenje. P3 moment se može odvojiti na terminalni središnji i relativni rad istim (3) prethodnog izvještaja.

## 4. Jojo/trzaj novih terminalnih momenata — egzaktna dinamička veza

Koristimo jedan **fiksni** terminal T (ili T_* na regularnom prefiksu), stvarni \(K=U(T,t)\) i puni \(a=Ku,\ g=Kb\). Za svako dovoljno glatko izvorno f(t), derivacija donjega vremena semigrupe:
\[
\frac d{dt}K_{T,t} f(t)=K_{T,t}\mathscr L f(t),\quad \mathscr L=D_t-\nu\Delta.
\]
Tako \(a'=-g,\ a''=-h,\ a'''=-k\), s \(h=K\mathscr L b,\ k=K\mathscr L²b\). Ovo je vremenski izvor stvarnog tlaka, ne propisani signal.

Za \(b=\nabla p\), Poissonova regeneracija iz prethodnog rada \(\mathscr L p=2u\cdot b+\mathcal C\) s punim kanonskim tlakom daje
\[
\mathscr L b=\nabla(\mathscr L p)-(\nabla u)^T b
=(\nabla u)^T b+2H_pu+\nabla\mathcal C .
\tag{J1}
\]
\(\mathscr L b\) općenito **nije gradijent**. Materijalno ubrzanje \(A=D_tu=-b+\nu\Delta u\), materijalni trzaj \(\mathfrak j=D_t A\) (nije samo \(u_{tt}\)), odnosno iz punog NS,
\[
\boxed{\mathscr L b=-\mathfrak j+2\nu\Delta A-\nu[\Delta,u\cdot\nabla]u-\nu²\Delta² u.}
\tag{J2}
\]
\([\Delta,u\cdot\nabla]u=(\Delta u\cdot\nabla)u+2\sum_i(\partial_i u\cdot\nabla)\partial_i u\). Svi stvarni viskozni međučlanovi i povrate obavezno zadržati. Ovo nije tretiranje trzaja kao nove sile.

Za bilo koju glatku entropiju Ψ i \(C_\Psi=\int\Psi(a)\):
\[
\boxed{C_\Psi'=-\int D\Psi(a)\cdot g,\quad C_\Psi''=\int D²\Psi(a)[g,g]-\int D\Psi(a)\cdot h.}
\tag{J3}
\]
Npr. \(\Psi_p=|a|^p/p\), p≥3; Hessian PSD, na nuli se čita kontinuirani limit. Pozitivni kvadrat i potpisana regeneracija/trzaj na istoj putanji. Za općenitu kutnu entropiju Hessian ne mora biti PSD, pa se kvadratna interpretacija odnosi na konveksne entropije.

**Jojo kao točan suparnički balans.** Za pozitivnu konveksnu p-homogenu Ψ, \(D²\Psi(a)a=(p-1)D\Psi(a)\), \(D²\Psi(a)[a,a]=p(p-1)\Psi(a)\). Definiraj \(\lambda=-C_\Psi'/(pC_\Psi)\). Kad je C>0,
\[
\boxed{(C_\Psi^{1/p})''=\frac{C_\Psi^{1/p-1}}p
\left[\int D²\Psi(a)[g-\lambda a,g-\lambda a]-\int D\Psi(a)\cdot h\right].}
\tag{J4}
\]
Oduzeta baš radijalna komponenta ukupne promjene norme; ostaje PSD kvadrat nelinearnog relativnog odziva i ista signed kontrakcija trzaja. Na stvarnom maksimumu C' =0, C''≤0, pa \(\int D\Psi\cdot h\ge\int D²\Psi[g,g]\); na minimumu obrat. Nije dozvoljeno zaključiti da mora doći do maksimuma. Za više momenata svi \(h=K\mathscr L b\) dolaze iz istoga (J1); zajednički jerk Gram može koristiti gradient \(\nabla(\mathscr L p)\) tek nakon što se stvarni correction \(-(\nabla u)^Tb\) zadrži. Nema novog pressure budgeta.

**Dinamičko predviđanje intervala.** Za p≥4 (glatki radial),
\[
C_\Psi'''=-\int D³\Psi(a)[g,g,g]+3\int D²\Psi(a)[g,h]-\int D\Psi(a)\cdot k.
\tag{J5}
\]
Za \(\Psi=|a|^p/p\), npr.
\[
|C'''|\le (p-2)(p-1)\|a\|_\infty^{p-3}\|g\|_\infty\|g\|₂²
+3(p-1)\|a\|_\infty^{p-2}\|g\|₂\|h\|₂
+\|a\|_\infty^{p-2}\|a\|₂\|k\|₂ .
\]
Sve norme pasivnih slika kontrolirane su kontrakcijama stvarnih izvora u,b,\(\mathscr L b,\mathscr L² b\). Rigorozni M je gornji sup desne strane na unaprijed certificiranom regularnom intervalu (ne empirijska pretpostavka). Tada \(C'(t+s)\in C'(t)+sC''(t)\pm Ms²/2\). Suprotni certificirani znakovi daju postojanje obrata; znak C'' kroz prozor može dati jedinstvenost. Potpuni kontinuumski M i residual interval certifikat nisu provedeni za numeričku putanju ispod. Nema univerzalnog redoslijeda obrata ili prediktivnosti do proizvoljnog T_*.

## 5. NEMESIS: jedan isti terminal, četiri momenta, stvarni trzaj

Na stvarnoj istoj periodičkoj 2D3C putanji iz materijalne pripreme, \(u_h=e^{-\nu t}(\sin y,\sin x),w_0=3\cos x,\nu=.02,\ p=e^{-2\nu t}\cos x\cos y\), jedan fiksni **T=2**. Nekoliko različitih izvornih t, izvorni w(t) integriran pasivnom punom jednadžbom; zatim 3+2+2 pasivne komponente a,g,h na istom stvarnom driftu. \(b_t-\nu\Delta b=0\) za ovu klasu; \(\mathscr L b=u_h\cdot\nabla b\) računat stvarnim Fourierovim izvorom, ne konačnom razlikom. Fourier Galerkin ±N, RK4, 8N+1 kvadratura za p4,6,8 polinome; p3 kvadratura nije polinomski egzaktna. N8 dt=.005 i N12 dt=.0025. [Kod](terminal_moment_jerk/reproduce.js), [rezultati](terminal_moment_jerk/results.json).

Kod t=1, N12:
- p4 C′ = .38645086104, središnja razlika \([C(1.01)-C(.99)]/.02=.38643248403\).
- p4 C″ = −.41844233042, središnja razlika C′ −.41840977930.
- p3 i p6,p8 isti odgovarajući finite-difference znakovi; zapisane sve razlike.

Kod t=1.5, svi momenti još rastu \(C'>0\), ali stvarni trzaj već nadvlada pozitivne kvadrate:
| p | C′ | pozitivni Hessian | signed jerk | C″ |
|---:|---:|---:|---:|---:|
|3| .03036767| .89206047| −1.05473349| −.16267302|
|4| .09058760| 2.05654377| −2.70779207| −.65124829|
|6| .46200823| 13.28300085| −19.98533036| −6.70232951|
|8| 1.19553163| 99.04472759| −160.38891060| −61.34418302|

Na t=1.75 svi C′ su negativni. Numerička linearna interpolacija znakova (ne certifikat, ne nužno jedinstvenost):
- p8 ~1.52276, p6 ~1.57807, p4 ~1.65141, p3 ~1.69929.
- Newton samo od t=1.5 iz stvarnog C′,C″ predviđa približno 1.51949, 1.56893, 1.63910, 1.68668. Obje kontrole potvrđuju uzorkovane znakove i zakrivljenost. Globalna Z još raste, prvi Z doubling oko 1.73933 na ranijoj gušćoj kontroli. Dakle konkretan primjer gdje različiti terminalni momenti daju različite signale obrata prije Z rekorda, ne isti trenutak. Ne tvrdi se da su to obrati aktualnih nereduciranih Eulerian Lp normi ili univerzalni prvi znak kočenja. Terminal T=2 je retrospektivni kontrolni test; za predikciju unaprijed potrebno je neovisno certificirati budući drift na traženom intervalu.

## 6. Status i prioritet

**DOKAZANO:** (K1)–(K3) iz punih 3DNS, cijela izričita početna klasa globalna; širi p3/Z small-data certifikat. (J1)–(J5) egzaktni identiteti na regularnim prefiksima, bez zanemarenih komutatora. **UVJETNO:** signed p3 certifikat za veće podatke; terminalni A clock i shared Gram iz prethodnog rada. **NUMERIČKI:** puni stvarni 2D3C drift, različiti momentni udubljeni obrati i potpisani jerk. **OPEN:** iz pune dinamike dokazati signed p3 budget/ili multi-Gram cap za velike proizvoljne konfiguracije i ekstremni B; kontinuumski intervalni certifikati obrata. 
**GLOBAL REGULARITY za \(\mathcal K_{34}\) i navedenu p3/Z klasu: DOKAZANO. Opći Clay problem: OPEN. ¾D₃ netaknuto.**
