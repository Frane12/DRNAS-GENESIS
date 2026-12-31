# DRNAS — A: potpisana obnova visokih trojki, Bernoullijev dotok i povratci

31. prosinca 2026. **A OPEN; globalna regularnost OPEN. ¾D₃ nije korišten.**

Glavni rezultat ove bilješke jest uvjetna, ali eksplicitna redukcija traženog idealnog rada na *potpisani izvor visokih trojki iz konačno mnogo prethodnih rekorda*, uz uniformno mali ostatak. U istom fluidu izvodimo i točnu lokalnu vezu tog izvora s Bernoullijevom energetskom bilancom. **Ne dokazujemo traženu gornju ogradu log 2**: nedostaje predznak koji bi povezao ta dva računa na istom beskonačnom nizu.

Polazište: [main 96213e5](https://github.com/Frane12/DRNAS-GENESIS/commit/96213e5a0d3afba8f19ca9fa1800aaadf016f905), posebno (L1), (L2), (L6)–(L9); prethodni rad na [triadama i obnovi](https://github.com/Frane12/DRNAS-GENESIS/blob/96213e5a0d3afba8f19ca9fa1800aaadf016f905/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial/MIDDLE_CORE_PRESSURE_TRIAD_RENEWAL.md). Rezultati koji upotrebljavaju njihove hipoteze označeni su uvjetno. Nije proveden potpuni neovisni audit svih prethodnih lema.

## 1. Isti fluid i pretpostavke

Na glatkom prefiksu stvarne neforsirane 3DNS na ℝ³ pišemo

\[
\partial_tu+(u\cdot\nabla)u+\nabla p=\nu\Delta u,
\quad\operatorname{div}u=0,\quad
Z=\tfrac12\|\omega\|_2^2,\quad\omega=\nabla\times u.
\]

$P(f)=\int\omega_f\cdot S_f\omega_f$, $A_f=\|\Delta f\|_2^2$ i

\[
\mathcal B_{\rm id}(f)=\int\lambda_{\max}(S_f)|\omega_f|^2
 -\nu\int|\nabla|\omega_f||^2.
\]

$R_j$ su uzastopni prvi rekordi s $R_{j+1}=2R_j$, a $I_j=[t_j,t_{j+1}]$. Izvod ispod pretpostavlja ranije A-ograde na cijelom kasnom intervalu, uključujući povratke:

\[
c_MR_j\le Z(t)\le2R_j,\quad
c_M\frac{\nu^3}{R_j^2}\le |I_j|\le C_M\frac{\nu^3}{R_j^2},\quad
\|u(t)\|_\infty\le C_M\frac{R_j}{\nu},\quad
\|\nabla u(t)\|_\infty\le C_M\frac{R_j^2}{\nu^3}.\tag{A}
\]

Konstante su uniformne po kasnim $j$, ali mogu ovisiti o podacima, viskoznosti i A-ogradi. Ovdje ih **koristimo kao hipoteze**, a ne proglašavamo novi nezavisni dokaz njihovih prethodnih izvoda. Izvorni visoki rez s maina je $h_j=P_{|\xi|>K_j}u$ uz $K_j\asymp R_j^{2/5}$. Zamrznut je na cijeloj povijesti pojedinog rekorda.

Ciljani idealni integral je točno

\[
\mathcal I_j=\int_{I_j}\frac{\mathcal B_{\rm id}(h_j)}{Z}\,dt.
\]

Donji jaz za njega koristimo samo kao prethodno dokazivanu **uvjetnu** pretpostavku:

\[
\mathcal I_j\ge\log2+\delta-\epsilon_j,\quad
\delta>0,\quad\epsilon_j\to0.\tag{B}
\]

Ne koristimo identitet $\int Z'/Z=\log2$ za izvođenje dolje navedene gornje ograde.

## 2. Kontrolirano približavanje produkcije stvarnoj skali jezgre

Fiksirajmo $0<\kappa<1$. Na rekordu $j$ postavimo još jedan **pomoćni**, na tom rekordu nepomičan rez

\[
q_j=\kappa R_j/\nu^2,\qquad v_j=P_{|\xi|>q_j}u.
\]

Za svaki fiksni $\kappa$ vrijedi $K_j<q_j$ za sve dovoljno velike $j$. Neka je $d=h_j-v_j$, dakle $d$ sadrži samo valove $K_j<|\xi|\le q_j$. Fourierov Cauchy daje

\[
\|\nabla d(t)\|_\infty
 \le Cq_j^{3/2}\|\nabla u(t)\|_2
 \le C_M\kappa^{3/2}\frac{R_j^2}{\nu^3}.\tag{1}
\]

Razvijemo li $P(h_j)-P(v_j)$, u svakom kubičnom članu barem je jedan gradijent od $d$. Taj stavimo u $L^\infty$, a druga dva u $L^2$. Posljedično

\[
\int_{I_j}\frac{|P(h_j)-P(v_j)|}{Z}\,dt
\le C_M\kappa^{3/2}.\tag{2}
\]

Ovo je apsolutna kontrola **produkcije**, ne tvrdnja da su cijeli idealni funkcionali približno jednaki. Posebno ne mijenjamo $\nabla|\omega_{h_j}|$ u onaj od $v_j$, što bi zahtijevalo dodatnu kontrolu blizu nula vrtložnosti.

Postavimo točno za izvorni $h_j$

\[
g_j=\int_{I_j}\frac{\int(\lambda_{\max}(S_{h_j})-\xi_{h_j}^TS_{h_j}\xi_{h_j})|\omega_{h_j}|^2}{Z}\,dt,\qquad
 d_j=\nu\int_{I_j}\frac{\int|\nabla|\omega_{h_j}||^2}{Z}\,dt.
\]

Tada je

\[
\mathcal I_j=\int_{I_j}\frac{P(v_j)}Z\,dt+g_j-d_j+O_M(\kappa^{3/2}).\tag{3}
\]

Nema nove debitne stavke za smjernu viskoznost: $g_j$ je eigenline gubitak, a $d_j$ je upravo član iz definicije istog idealnog numeratora.

## 3. Točna Duhamelova težina uz sve povratke

Označimo stvarnu solenoidalnu silu

\[
F=-(u\cdot\nabla)u-\nabla p=-\mathbb P[(u\cdot\nabla)u].
\]

$\mathbb P$ je Lerayev projektor; jednakost **uključuje puni kanonski tlak**, čiji je gradijent određen jednadžbom. Za svaki $j$, s rezom $q_j$ fiksiranim i u ranijoj povijesti,

\[
(\partial_t-\nu\Delta)v_j=P_{>q_j}F.
\]

Neka $\Theta_j(p,q,t)$ označava Fourierovu potpunu trojku za
$P(v_j)=\int\omega_{v_j}\cdot S_{v_j}\omega_{v_j}$, s $k=-p-q$ i
$\Sigma=|p|^2+|q|^2+|k|^2$. Primjer definicije po Fourierovoj konvenciji jest kontrakcija $(ip\times\widehat v_j(p))\cdot\widehat S_{v_j}(q)(ik\times\widehat v_j(k))$, s pripadajućom normalizacijom mjere. $\mathcal J_j$ je zbroj triju izraza dobivenih zamjenom jednog faktora s $P_{>q_j}F$. Produktno pravilo daje

\[
\partial_t\Theta_j+\nu\Sigma\Theta_j=\mathcal J_j.\tag{4}
\]

Fiksirajmo raniji stvarni regularni početak $a=t_{j_0}$ i definirajmo za $s\le t_{j+1}$

\[
\mathcal K_j(\Sigma,s)=
\int_{\max\{t_j,s\}}^{t_{j+1}}
\frac{e^{-\nu\Sigma(t-s)}}{Z(t)}\,dt.\tag{5}
\]

Za $s>t_{j+1}$ jezgra je nula. Duhamel i Fubini daju

\[
\begin{aligned}
\int_{I_j}\frac{P(v_j)}Z\,dt
={}&\operatorname{Re}\!\iint\mathcal K_j(\Sigma,a)\Theta_j(p,q,a)\,dp\,dq\\
&+\operatorname{Re}\!\int_a^{t_{j+1}}\!\iint
 \mathcal K_j(\Sigma,s)\mathcal J_j(p,q,s)\,dp\,dq\,ds.
\end{aligned}\tag{6}
\]

Fourierove normalizacijske konstante uključene su u mjeru. $Z(t)$ je **stvarna nemonotona enstrofija** na cijelom intervalu, a integral po $s$ uključuje pozitivne i negativne doprinose te sve ranije povratke. Početni rub u (6) nije postavljen na nulu.

## 4. Procjena starog izvora i konačna povijest

Sve tri frekvencije u (4) veće su od $q_j$, pa je
$\Sigma\ge3q_j^2$. Iz (A), za $s\le t_j$,

\[
0\le\mathcal K_j(\Sigma,s)
\le\frac{e^{-\nu\Sigma(t_j-s)}}{c_MR_j\nu\Sigma}.\tag{7}
\]

Za bilo koji fiksni broj $L\ge1$ i $s\le t_{j-L}$ duljine rekorda daju

\[
\nu\Sigma(t_j-s)\ge c_M\kappa^2 4^L.\tag{8}
\]

Za kontrolu *iznosa* odbačenog starog dijela, ne za promjenu predznaka zadržanog dijela, koristimo elementarnu trojnu Fourierovu ogradu. Budući da je
$|p||q||k|/\Sigma\le\min(|p|,|q|,|k|)$, Young i Cauchy daju

\[
\iint\frac{|\mathcal J_j(s)|}{\nu\Sigma}\,dp\,dq
\le\frac C\nu\|F(s)\|_2\,G(s)^{3/4}A(s)^{1/4},\quad
G=\|\nabla u\|_2^2,\ A=\|\Delta u\|_2^2.\tag{9}
\]

Upotrijebljena je i $\|\widehat v\|_1\le C G_v^{1/4}A_v^{1/4}$. Sve je filtriranje ovdje ortogonalno u $L^2$. Iz (A), pune jednadžbe i postojeće enstrofijske bilance slijedi

\[
\int_{I_i}\|F\|_2^2\,dt\le C_M\nu R_i,\qquad
\int_{I_i}G^{3/2}A^{1/2}\,dt\le C_M\nu R_i.\tag{10}
\]

Naime, $\|F\|_2\le\|u\|_\infty\|\nabla u\|_2$; a iz $\nu\int_{I_i}A=\int_{I_i}P(u)-R_i$ i (A) dobiva se $\int_{I_i}A\le C_MR_i/\nu$. Procjena norme upotrebljava stvarnu postojeću viskoznost; ne skida je ponovno u ciljnom radu i ne dira ¾D₃.

Cauchy po svakom starijem intervalu, (7)–(10) i $\sum_{i\le j-L-1}R_i/R_j\le2^{-L}$ sada daju

\[
\boxed{\left|\operatorname{Re}\!\int_a^{t_{j-L}}\!\iint
\mathcal K_j\mathcal J_j\right|
\le C_M2^{-L}e^{-c_M\kappa^2 4^L}.}\tag{11}
\]

Prvi član u (6) zasebno je $o_{j\to\infty}(1)$ za fiksne $a,\kappa$: $u(a)$ je regularan, $\Theta_j(a)$ ima uniformnu apsolutnu trojnu $L^1$ ogradu, a toplinski faktor s $q_j\to\infty$ prigušuje ga kroz pozitivnu starost $t_j-a$. Ova procjena uklanja *izričiti stari izvor u Duhamelovoj jednadžbi trojke*. Polja koja ulaze u noviji izvor nose cijelu prethodnu povijest; ne tvrdimo da je fluid zaboravio tu povijest.

Definirajmo zato sa stvarnim, **potpisanim** izvorom

\[
\mathcal S_{j,L}^{\kappa}=
\operatorname{Re}\!\int_{t_{j-L}}^{t_{j+1}}\!\iint
\mathcal K_j(\Sigma,s)\mathcal J_j(p,q,s)\,dp\,dq\,ds.
\]

Za $j-L\ge j_0$ (3), (6) i (11) daju

\[
\boxed{\mathcal I_j
=\mathcal S_{j,L}^{\kappa}+g_j-d_j+\mathcal E_{j,\kappa,L},
\quad |\mathcal E_{j,\kappa,L}|\le
 C_M\!\left(\kappa^{3/2}+2^{-L}e^{-c_M\kappa^24^L}\right)+o_j(1).}
\tag{12}
\]

Granice biramo redom: najprije fiksni mali $\kappa$, zatim dovoljno veliki fiksni $L$, pa $j\to\infty$. U (12) ostaju stvarni znakovi izvora, sve povratne faze, isti $Z(t)$ i početni rub pod kontrolom. Izvorna definicija $\mathcal I_j$ nije promijenjena.

Iste norme daju samo grubu ogradu $|\mathcal S_{j,L}^{\kappa}|\le C_M\sum_{i=j-L}^jR_i/R_j\le 2C_M$. Vrijedi i $g_j\le C_M$ na osnovi (A) i (1). Dakle dobivamo konačnu ogradu reda jedan po rekordu, ali njezina konstanta nije $\log2$ i time ne rješava (21). Uzimanje apsolutnih vrijednosti upravo tu gubi potreban predznak.

Konkretan dijagonalni izbor je

\[
L_\kappa=\left\lceil2\log_2(1/\kappa)\right\rceil.
\]

Tada je $2^{-L_\kappa}e^{-c_M\kappa^24^{L_\kappa}}\le\kappa^2e^{-c_M/\kappa^2}$. Budući da je pogreška u (12) uniformna po kasnom $j$, za blokovne prosjeke slijedi egzaktnija formulacija cilja:

\[
\boxed{\begin{aligned}
&\liminf_{J\to\infty}\frac1J\sum_{j=J}^{2J-1}\mathcal I_j\\
&\quad=\lim_{\kappa\downarrow0}\liminf_{J\to\infty}\frac1J
\sum_{j=J}^{2J-1}(\mathcal S_{j,L_\kappa}^{\kappa}+g_j-d_j).
\end{aligned}}\tag{12a}
\]

Redoslijed je bitan: za svaki $\kappa$ uzme se odgovarajući konačni $L_\kappa$, potom se šalje $J\to\infty$, i tek onda $\kappa\downarrow0$. To je identitet granica s uniformno kontroliranom pogreškom, **ne** njihova gornja ograda i ne uporaba neto identiteta log 2.

## 5. Puni tlak i iste prostorne zone

Za isti $v_j$ i $p_j=P_{>q_j}p$ definirajmo puni filtracijski tenzor

\[
\tau_{ik}=P_{>q_j}(u_i u_k)-(v_j)_i(v_j)_k,\qquad
 e_v=|v_j|^2/2.
\]

Na cijelom fiksnom intervalu $I_j$ vrijedi egzaktno

\[
\partial_t(v_j)_i+\partial_k[(v_j)_i(v_j)_k+\tau_{ik}]
 +\partial_i p_j=\nu\Delta(v_j)_i.\tag{13}
\]

$p_j$ je projekcija **punog stvarnog tlaka**, a ne tlak zasebnog fluida $v_j$. Za proizvoljnu glatku vremenski ovisnu prostornu težinu $\phi$ vrijedi

\[
\begin{aligned}
\frac d{dt}\int\phi e_v+\nu\int\phi|\nabla v_j|^2
={}&\int e_v(\partial_t+\nu\Delta)\phi\\
&+\int\big[(e_v+p_j)v_j+\tau^Tv_j\big]\cdot\nabla\phi
 +\int\phi\,\tau:\nabla v_j.
\end{aligned}\tag{14}
\]

Za isti $\phi$ ukupni fluid zadovoljava

\[
\frac d{dt}\int\phi e_u+\nu\int\phi|\nabla u|^2
=\int e_u(\partial_t+\nu\Delta)\phi
 +\int(e_u+p)u\cdot\nabla\phi.\tag{15}
\]

Odabir $\phi(t,x)=\chi(|x-x_*|/\sqrt{\nu(T-t)})/|x-x_*|$, s glatkim rezom $\chi$ podržanim u fiksnom prstenu sličnosti, stavlja obje bilance na isti stvarni pokretni prsten i u isti vremenski blok. **Treba zadržati** $\partial_t\phi$, $\Delta\phi$, derivate reza i oba vremenska ruba; sama pozitivnost (L9) za drugi težinski izraz ne daje im predznak.

Neka je $\ell_j=u-v_j$. Na istoj težini vrijedi

\[
e_u=e_v+\tfrac12|\ell_j|^2+v_j\cdot\ell_j.\tag{16}
\]

Pri oduzimanju (14) od (15) član $\int\phi\tau:\nabla v_j$ pojavljuje se s obrnutim predznakom u komplementu. Miješani član u (16), svi tlačni presjeci, tok $\tau^Tv_j$ i rubovi moraju ostati. Ne postoje dva neovisna budžeta energije za isti fluid.

Pri prelazu s $I_{j-1}$ na $I_j$ mijenja se i $q_j$. Ako $E_j(t)=\int\phi(t)e_{v_j}(t)$, zbrajanje integriranih bilanci daje stvarni rubni skok

\[
\sum_{j=m}^{n-1}[E_j(t_{j+1})-E_j(t_j)]
=E_{n-1}(t_n)-E_m(t_m)
 +\sum_{j=m+1}^{n-1}[E_{j-1}(t_j)-E_j(t_j)].\tag{17}
\]

Taj skok nije automatski nenegativan pod prostornom težinom i ne smije se ispustiti.

Napokon, ista stvarna $\tau$ ulazi i u visoku enstrofiju:

\[
\frac d{dt}\frac12\|\nabla v_j\|_2^2
=P(v_j)-\nu A_{v_j}
 +\int(\partial_\ell\tau_{ik})(\partial_{\ell k}(v_j)_i).\tag{18}
\]

U lokalnoj energiji pojavljuje se $\tau:\nabla v_j$; u (18) druga kontrakcija s dodatnim derivacijama. (13)–(18) zato spajaju tlak, zone i međupojasnu obnovu na istoj putanji, ali **ne daju međusobni predznak** tih dvaju doprinosa.

## 6. Točno preostali potpisani korak

Prema (12), (B) prisiljava za svake fiksne $\kappa,L$ zadovoljavajuće hipoteze

\[
\liminf_{J\to\infty}\frac1J\sum_{j=J}^{2J-1}
(\mathcal S_{j,L}^{\kappa}+g_j-d_j)
\ge\log2+\delta-
 C_M\!\left(\kappa^{3/2}+2^{-L}e^{-c_M\kappa^24^L}\right).\tag{19}
\]

Za isti fizički centar i iste primateljske blokove, ako vrijedi i prethodni (L8), potrebno je

\[
\nu^{-2}\!\int_{t_j}^{t_{j+H}}\!\left[
\mathcal J_{\rm Be}-\nu\int\frac{|\nabla u|^2}{|x-x_*|}\,dx
-2\pi\nu|u(x_*,t)|^2\right]dt\ge c_0H-C_0.\tag{20}
\]

U (19) izvor za svaki pojedini primateljski rekord uključuje njegovih $L$ prethodnih intervala; u (20) krajevi su točno $t_j,t_{j+H}$. To su uvjeti za **istu** putanju. (14)–(18) pokazuju što se mora zadržati kad se pokuša njihovo zajedničko potpisano ograničenje.

Neovisna procjena koja bi, za odabrane $\kappa,L$ i neku $\eta$ s

\[
\eta+C_M(\kappa^{3/2}+2^{-L}e^{-c_M\kappa^24^L})<\delta,
\]

dala

\[
\liminf_{J\to\infty}\frac1J\sum_{j=J}^{2J-1}
(\mathcal S_{j,L}^{\kappa}+g_j-d_j)\le\log2+\eta,\tag{21, OPEN}
\]

isključila bi A u sklopu navedenih hipoteza. Jači dokaz s desnom stranom $\log2$ bio bi također dovoljan. Ovakvu gornju ogradu nismo dobili. Posebno, (19) i (20) sami su nužni uvjeti i njihova istodobnost nije kontradikcija. Ne zaključujemo da je $\mathcal S$ sam po sebi pozitivan: $g_j-d_j$ mora ostati.

## 7. Kontrole i granice

Priložena skripta `DRNAS_A_tlak_trijade_provjere.py` provjerava predznake (14) i (18) na jednom glatkom divergencijski slobodnom periodičnom polju koristeći puni tlačni član i fiksni spektralni rez. Na mreži $24^3$ apsolutni reziduali bili su:

- visoka enstrofijska bilanca: $0$ u ispisanoj preciznosti;
- lokalna težinska energetska bilanca: $2.793\times10^{-16}$;
- Duhamel/Fubinijeva jezgra za nemonoton sintetski $Z$: $4.163\times10^{-17}$.

Ovo su aritmetičke provjere identiteta, ne vremenska simulacija pune A-putanje, ne test singularnosti i ne dokaz ograde (21). U izvještaju je korištena stvarna viskoznost koja se već nalazi u odgovarajućim jednadžbama; nema dodatnog trošenja ¾D₃.