# DRNAS — lokalni kvadrat (54) i zajednički Hessianov adjungirani odgovor

**GLOBAL REGULARITY — OPEN. ¾D₃ STROGO NETAKNUTO.** Polazišta [3170d92f](MIDDLE_CORE_PRESSURE_RENEWAL_JOINT_MIN_AND_OVERLAP.md), [43b0a7f5](MIDDLE_CORE_PRESSURE_TRIAD_RENEWAL.md) i [tlačni (14)–(19a)](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md). Radimo na istoj proizvoljnoj glatkoj neforsiranoj R³ evoluciji; $E=\|u\|_2^2/2$, $Z=\|\nabla u\|_2^2/2$, $Y=Z'=P(u)-\nu A$, $A=\|Lu\|_2^2$, $L=-\Delta$, $R_i=2^iZ(a)$, $m_i=\int_{I_i}Z$, $X_i=R_i m_i/\nu^3$. Svi potpuni prvi dosezi, uključujući padove i povratke unutar $I_i$, ostaju u dokazima. Konačni slom se pretpostavlja samo da se prouče njegovi nužni uvjeti.

## 1. CORE: apsolutni potpisani ostatak prije odabira vremena

**DOKAZANO, neovisni CORE PASS.** Fiksni regularni početak a. Neka $z=U(t,a)u(a)$, $w=u-z$, $B=\Pi w=u-\Pi z$, $G_h=\|\nabla h\|_2^2$, $A_h=\|Lh\|_2^2$, i $S_*=-\Pi[(w\cdot\nabla)B]$. Točno integriranjem po prostoru
$$
\langle S_*,LB\rangle
=-\int\partial_k w_i\,\partial_iB_l\,\partial_kB_l
+\frac12\int \operatorname{div} w |\nabla B|^2 .\tag{55}
$$
Pozitivan rubni volumenski član ostaje jer w općenito nije solenoidalan. $\operatorname{div}w=-\operatorname{div}z$. Za $u$ isti prvi član daje $P(u)$, a divergencijski je nula. Teleskopska razlika ima u svakom članu $\nabla z$ ili $\nabla\Pi z$ i druga dva gradijenta. Hölder $6,12/5,12/5$, Soboljev i interpolacija $\|\nabla h\|_{12/5}\le C G_h^{3/8}A_h^{1/8}$ daju
$$
\boxed{|\langle S_*,LB\rangle-P(u)|
\le C\sqrt{A_z}(G_u+G_B)^{3/4}(A_u+A_B)^{1/4}.}\tag{56}
$$
Divergencijski član ima istu ogradu. Istočasna viskozna razlika ima
$|A_B-A_u|\le\sqrt{A_z}(\sqrt{A_B}+\sqrt{A_u})$. Po (20),(22), $\sup G_z+\int A_z<\infty$ za fiksni a i $\int G_z<\infty$; $G_B\le C(G_u+G_z)$ i $A_B\le C(A_u+A_z)$. Stoga na cijelom repu s $R_\flat=R_i$ na $I_i$ vrijedi
$$
\int (G_u+G_B)^3/R_\flat^2<\infty,\qquad
\int (A_u+A_B)/R_\flat^2<\infty .
$$
Koristimo $\sum m_i<\infty$ i u (20) točan rub cijelog udvostručenja. Vremenski Hölder $2,4,4$ u (56) nakon /R_\flat daje konačnost cijelog integrala; viskoznu razliku kontrolira Cauchy. Dakle
$$
 r_i=R_i^{-1}\int_{I_i}|\langle S_*,LB\rangle-\nu A_B-Y|dt,\qquad
\boxed{\sum_i r_i<\infty .}\tag{57}
$$
Ovo je apsolutna sumabilnost na cijelom $I_i$, prije izbora bilo kojeg primateljskog podskupa. Nema pretpostavke $Y>0$ ili zamjene signala srednjakom.

## 2. Egzaktni lokalni kvadrat i istovremeni prostorno-vremenski preklop

Iz (35),(37),(34),(20) za $f_i^+$ slijedi
$$
R_i^{-1}\int_{I_i}|\langle f_i^+-S_*,LB\rangle|
 \le R_i^{-1}\sqrt{C\alpha_i^2\nu^4/m_i\cdot C R_i^2 m_i/\nu^4}
 \le C\alpha_i .\tag{58}
$$
Na ranim intervalima s $f_i^+=S_*$ greška je nula. Fiksni $\alpha$ je mala greška po rekordu, ne sumabilna.

Neka je $f_i^\#$ ortogonalni L² ostatak $f_i^+$ prema prostoru $\{\partial_a B: a=1,2,3\}$. Pseudoinverz stvarne Gramove matrice (ili infimum po racionalnim koeficijentima) obuhvaća degeneracije; mjerljivo. Krute translacije anihiliraju $LB$: $\langle \partial_aB,LB\rangle=0$ integracijom po prostoru. Isto za dopuštene cijelo-prostorne rotacije na njihovoj L² domeni, ali ovdje translacije dovoljne. Stoga za **svaki** mjerljiv $D\subset I_i$ (i signed $y_i(D)=\int_DY/R_i$):
$$
 p_i^\#(D)-\int_D\|f_i^\#-2\nu LB\|_2^2
 =4\nu\int_D(\langle f_i^+,LB\rangle-\nu A_B)dt,\quad
 p_i^\#(D)=\int_D\|f_i^\#\|_2^2 .\tag{59}
$$
To je širenje kvadrata, nije derivacija maske ili dodatni rub. Iz (57),(58):
$$
\boxed{\left|\frac{p_i^\#(D)-\int_D\|f_i^\#-2\nu LB\|_2^2}{4\nu R_i}-y_i(D)\right|\le r_i+C\alpha_i.}\tag{60}
$$
Ako $y_i(D)\ge\delta>0$, odabiremo dovoljno mali fiksni $\alpha$, zatim kasni i tako da $r_i+C\alpha\le\delta/2$, i iz nenegativnosti kvadrata
$$
\boxed{p_i^\#(D)\ge 2\delta\nu R_i.}\tag{61}
$$
Nema dijeljenja pri nulama. Nije dokaz da je $f^\#=2\nu LB$: to bi zahtijevalo nulti ostatak u (59), koji je stvarno mjerljiv i općenito nenult.

### 2.1. (54) vrijedi i za toplinski supremum iz §9

Desni Lebesgueovi točci D daju
$$
\lim_{\lambda\to\infty}\int_0^\infty \lambda e^{-\lambda v}1_D(s+v)dv=1
\quad\text{za skoro svaki }s\in D .
$$
To je jednostrana približna jedinica; npr. integracijom po dijelovima kumulativne funkcije duljine D u $[s,s+v]$ i dominacijom. Zato $\omega_{j,D}(s)=\sup_{\sigma\ge3K_j^2}\nu\sigma W_D(\sigma,s)=1$ skoro svuda na D. Tako $\widehat p_j^{\rm heat}(D)\ge p_j^{j,D}\ge p_j^\#(D)$, a §6.3 polazišta daje $1+V_j(D)\le C_\delta\chi_j(D)\overline X_j$ kad $y_j(D)\ge\delta$, s istim fiksnim malim α. Dobivamo
$$
\boxed{W_j^{\rm heat}(D)\ge c_{\nu,\delta}R_j/\overline X_j^2.}\tag{62}
$$
**CORE PASS.** Supremum po svim σ nije fizikalna težina svake stvarne trijade. Za konačni Galerkinov spektar s $\sigma_{\max}<\infty$ ne vrijedi taj limes niti $\omega=1$ na D. Čak za kontinuirani spektar na pojedinoj konačnoj σ i na kraju D, faktor je strogo manji od jedan. U §3 dajemo novu stvarno spektralnu kapu kojoj (62) ne mora vrijediti.

### 2.2. A: novi lokalni kvadrat sada omogućuje ISTE trenutke

Uzmimo upravo visoko-produktivni $D_j$ iz (41),(42), $y_j(D_j)\ge\delta$, $\sup X_j<\infty$. Prije lokalnog kvadrata (44) bila je tvrdnja o izvornim vremenima, ne o dokazano istim trenucima primatelja. Sada (61) baš na $D_j$ i (37) daju
$$
\int_{D_j}\int_{\Omega_j(s)}|\nabla B|^2\ge c\nu^3/R_j,\quad \Omega_j=\{|w_j^+|>V_j^*\}.
$$
Stari $\Pi z$ ima $\int_{I_j}G_{\Pi z}\le C|I_j|=o(\nu^3/R_j)$, pa isti donji red vrijedi za $\nabla u$. U A $|\Omega_j(s)|\le C(\nu^2/R_j)^3$ i $\|\nabla u\|_6^2\le C R_j^3/\nu^4$ na cijelom kasnom intervalu (kratko zaglađivanje pod dostignutim rekordom). Zato $\int_{\Omega_j}|\nabla u|^2\le C R_j$. Izdvajanje malih vrijednosti iz integrala na D i $|D|\le C\nu^3/R_j^2$ daju **jedan te isti** $D'_j\subset D_j$, $|D'_j|\ge c\nu^3/R_j^2$, na kojem (41),(42),(44) istodobno vrijede: jake stope Y i νA, pozitivni preostali tlak reda $R_j/\nu$, volumen reda $(\nu^2/R_j)^3$ i stvarna gradijentna masa reda $R_j$. To je stvarno vrijeme, ne samo susjedni prozor. Ne tvrdimo da su točke izvornog tlaka i odziva identične ili da su dvije maske prostora identične. Difuzija i transport ih povezuju.

Iz $y_j(D)\le C\mu_j(1+F_j(D))$, $\mu_j=2\nu m_j/E(a)$ i (62), na ovim značajnim skupovima u A **oba** F i W_heat imaju nužan geometrijski red barem $cR_j$. Zbog toga ne pokušavamo prisiliti gornji $O(J^2)$ tog supremumskog minimuma u A samim starim energetskim računom.

### 2.3. B: oscilacije i skupe iznimke

Ako se traži (48) na blokovima $\sum d_j\ge\delta J$, $\sum\min(F_j,W_j^{\rm heat})\le CJ^2$, pozitivni udio indeksa nužno ima $y_j(D_j)\ge c_\delta$ i $\min(F_j,W_j^{\rm heat})\le C_\delta J$ (uniformne sumabilne greške, zatim Markov). Jeftin F na takvim indeksima sili $\mu_j\ge c/J$. Njihov udio na kasnim blokovima teži nuli jer $\sum_{j\ge J}m_j\to0$. Preostali jeftini W_heat na pozitivnom udjelu zato zahtijeva
$$
\overline X_j\gtrsim\sqrt{R_j/J}. \tag{63}
$$
Uz $\overline X_j=(R_0/\nu^3)\sum_{i\le j}2^{2i-j}m_i$, stari $i\le3j/4-L\log_2(2+J)$ imaju doprinos najviše $C2^{j/2} (2+J)^{-2L}\sum m_i$, mali prema (63) za $L>1/4$. Nužan je stvarni kasniji ponderirani trošak, ne samo deklarirana rijetka velika oznaka. Geometrijski mali $m_i$ mogu još zadovoljiti taj režim; (63) nije kontradikcija. U nastavku nova spektralna cijena nije pokrivena ovim donjim argumentom.

## 3. Zadržavanje stvarne σ raspodjele, bez ranog supremuma

### 3.1. Prirodni srednji pojas stvarno nosi potpisani rad

**DOKAZANO, neovisni CORE PASS.** Na $D\subset\Theta_j$, $y_j(D)\ge\delta$ i $A_u\le C R_j^3/\nu^4$ iz pozitivnog Y. Za donju granicu $\sigma\le(\kappa R_j/\nu^2)^2$ svi valovi su mali, pa iz (23) i $\||k|\widehat u_{\le K}\|_1\le CK^{3/2}\sqrt{G_u}$ slijedi apsolutna masa $\le C\kappa^{3/2}R_j^3/\nu^3$ u trenutku. Za visoku $\sigma\ge(\Lambda R_j/\nu^2)^2$ barem jedan val ima $|k|\ge\Lambda R_j/(\sqrt3\nu^2)$. Zadržimo sva tri slučaja, visoki faktor stavimo u jednu od pozicija h,l u (24); $G_{hi}\le A/|k|_{\min}^2$. Gornja ograda je $C\Lambda^{-3/4}R_j^3/\nu^3$. Integrirano i /R_j obje repne apsolutne mase su najviše
$$
 C X_j(\kappa^{3/2}+\Lambda^{-3/4}).
$$
U A fiksiramo malu κ i veliku Λ ovisno o sup X i δ; u B uzimamo $\kappa_j=c_\delta(1+X_j)^{-2/3}$, $\Lambda_j=C_\delta(1+X_j)^{4/3}$. Budući da $\int_D P(u)/R_j\ge\delta$, stvarna potpisana srednja σ masa $\ge\delta/2$ ostaje i kad se prenese po (25),(32),(36) na tlakovo B i $f^+$ s dovoljno malim α, kasnim j. Prenosimo apsolutnu TV pogrešku, ne svaku fazu zasebno. Za fiksnu srednju σ u A na svakom s, preslagivanje ukupnog trajanja D odmah nakon s daje
$$
\nu\sigma W_D(\sigma,s)\le1-e^{-\nu\sigma |D|}
\le1-e^{-\Lambda^2\sup X}<1.
$$
Izvori stariji od $L H_j^*$ imaju faktor $\le e^{-\kappa^2 L}$. To je stvarni toplinski faktor na prirodnoj skali $\sigma\asymp R_j^2/\nu^4$, ne supremum σ→∞. Granica je data-ovisna i u B može nestati. Ne daje povoljan predznak automatski.

### 3.2. Nova kapica iz stvarnog spektralnog preklopa

Stavimo $k=-p-q$, $\sigma=|p|^2+|q|^2+|k|^2$, sva tri iznad fiksnog reza. Za stvarno $B(s)$ definiramo nenegativne majore:
$$
M_0(p,s)=\int\frac{|p||q||k|}{\sigma}|\widehat B(q,s)||\widehat B(k,s)|\,dq,\qquad
M_w(p,s)=\int\frac{|p||q||k|}{\sigma}[\nu\sigma W_D(\sigma,s)]
|\widehat B(q,s)||\widehat B(k,s)|\,dq.
$$
Stavimo $\eta_{j,D}=M_w/M_0$ gdje $M_0>0$, inače 0. Tada $0\le\eta\le\omega_{j,D}$. Po (23), simetrija svih triju zamjena daje stvarnu apsolutnu $\mathcal L_j(f,D)\le C/(\nu R_j)\int ds dp |\widehat f^\#| M_w$ (translacije neutralne, za rotacije rabimo $\mathcal L^\sigma$). **Tek ovdje** uzimamo apsolutnu gornju ogradu: brojnik i χ računaju se iz stvarnog potpisanog σ zbroja, ne iz M_w. Dvostruki Cauchy s $\sqrt\eta$ u spektru i vremenu daje
$$
p_i^{\rm spec}(j,D)=\int_{I_i}\int\eta|\widehat f^\#|^2,\quad
H_i^{\rm spec}(j,D)=R_i^{-2}\int_{I_i}\int\eta M_0^2,\quad
\mathcal L_j\le C\nu^{-1}\sqrt{\widehat p^{\rm spec}_j\widehat H^{\rm spec}_j}.
$$
Hat koristi iste $2^{i-j}$ i izvore $s\le t_{j+1}$. Fourier Young i $|p||q||k|/\sigma\le |q|/2$ daju $\|M_0\|_2\le C G_B^{3/4} A_B^{1/4}$, dakle $\widehat H^{\rm spec}\le C\widehat H$. Stvarna spektralna kapa
$$
 W_j^{\rm spec}(D)=\frac{\chi_j(D)^2\widehat p^{\rm spec}_j}{\nu^2(1+V_j(D))^2}\le W_j^{\rm heat}(D)
$$
valjana je u (33),(47),(48). Ne dobivamo (62) za W_spec, jer η može biti vrlo mala i na D. Nema prerane zamjene stvarnih frekvencija beskonačnom σ; mjeri se stvaran preklop izvora s drugim dvama faktorima. Za još oštriji potpisani test ostavljamo stvarni vektorski Rieszov integrand (49) bez modula do posljednjeg skalarnog sparivanja; ova nenegativna kapa nije identična toj kontrakciji. **OPEN:** pokazati dovoljno mali W_spec uz značajan tlačni manjak, ili potpisanu gornju ogradu jedinstvenog duala.

## 4. Egzaktna gradijentna evolucija zajedničkog vektorskog duala

**DOKAZANO, CORE PASS.** $\mathcal D^*=-\partial_r-u(r)\cdot\nabla-\nu\Delta$. Za stvarni (49) pišimo $A_{s,r}=U(s,r)^*L_i(s)$. Tada $\mathcal D^* A_{s,r}=0$ za $r<s$. Za $M=M_i(s,r,x)$ izvornu masku, u distribucijskom smislu
$$
\mathcal D^*(M A_{s,r})=(\mathcal D^*M) A_{s,r}-2\nu\nabla M\cdot\nabla A_{s,r}.
$$
Tu ostaju age-endpoint izvori iz derivacije indikatora i stvarna prostorna sučelja; ne brišemo ih. Ako dopustimo M na r=s, Leibniz daje i stvarni terminalni doprinos; pozitivna donja dob ga u (49) uklanja. Za direktni K iz (5), $\mathcal D^*K(t,r)=u(r)\cdot\nabla H_{t-r}b_t$, $K(t,t)=0$; analogni maskovni rub i ovaj stvarni izvor ostaju. Neka $\mathscr S$ označuje zbroj upravo tih distribucijskih izraza, uključujući sve rubove. Nakon sastavljanja cijele $\Xi$ možemo projicirati. Za $H=\Pi\Xi$, $G=(I-\Pi)\Xi$ dobivamo
$$
\boxed{\mathcal D^*G=(I-\Pi)\mathscr S+(I-\Pi)(u\cdot\nabla H)+\Pi[(\nabla u)^TG].}\tag{64}
$$
Ovdje je $\nabla u$ matrica $(\partial_j u_i)$. Zato što je G gradijent, $u\cdot\nabla G=\nabla(u\cdot G)-(\nabla u)^TG$. Maske ne komutiraju s projekcijom. Divergencija $Q=\operatorname{div}\Xi$ zadovoljava
$$
\mathcal D^*Q=\operatorname{div}\mathscr S+\partial_i u_k\,\partial_k\Xi_i.
$$
Kada su izvori dovoljno glatki za testiranje, stvarna razmjena između solenoidalnog H i gradijentnog G je
$$
 -\tfrac12\partial_r\|G\|_2^2+\nu\|\nabla G\|_2^2
 =\langle G,\mathscr S\rangle+\int H_i\partial_i u_k G_k .
$$
Pojavljuje se s protivnim znakom u H bilanci. Kruta translacija ne stvara tu razmjenu; deformacija može oba predznaka. Za grube maske ostaje distribucijska (64), ne proglašavamo slabo opravdanu kvadratnu bilancu bez regularizacije ili rubnog računa. Tlačni rad je točno
$$
\langle g,\Xi\rangle=\int p\,Q=\int u_a u_b\,\partial_a\partial_b L^{-1}Q,\quad
G=-\nabla L^{-1}Q,
$$
jer $Lp=\partial_a\partial_b(u_a u_b)$. Ovo je stvarni kinetički tenzor, ne novi neovisni tlak.

### 4.1. Glatka nemaskirana varijanta s točnim rubovima

Vraćanje slabog prostornog dijela izvornog (14) košta apsolutno sumabilno po (15),(16), pa možemo zadržati **samo vremenske age maske** za direktni dio. Za renewal uz fiksni b i $a_b(s)=\int_b^s U(s,r)g(r)dr$, stari $w(s)-a_b(s)=U(s,b)w(b)$ je jednoliko omeđen u L∞, pa stari izvor u (31) je L²_tL²_x i plaćen (32). Izvori prije b također su plaćeni na fiksnom prefiksu. Dijagonalno biramo $b_J\uparrow T_*$ dovoljno sporo, uz $b_J\le t_{\lfloor J/4\rfloor}$ i ispod početka svih direktnih dobi, s odbačenim radom o(J). Tada
$$
\Xi_R=-\int_{s\ge r}U(s,r)^*[(\nabla B)^T\Psi_*(s)]ds,\quad
A_j(r)=\int_{r+q_jH_j^*}^{r+d_j} f_j(t)U(t,r)^*b_t\,dt,\quad f_j=1_{D_j'}\ell
$$
(f_j=0 izvan rekorda). Možemo odbaciti nemaskirani čisti toplinski dio direktno jer je solenoidalan u cijelom prostoru; samo gradijentni dio A_j ostaje. Njegov izvor je stvarni rub
$$
\mathcal D^* A_j=f_j(r+q_jH_j^*)U(r+q_jH_j^*,r)^*b_{r+q_jH_j^*}
-f_j(r+d_j)U(r+d_j,r)^*b_{r+d_j}.
$$
Ne deriviramo indikator D' osim ovih pravih rubova. Izvor $\Xi_R$ je $-(\nabla B)^T\Psi_*$; njegov prostorni srednjak je nula po translacijskoj neutralnosti, nije nužno solenoidalan.

Za σ selektor fiksiran nakon stvarnog primljenog zbroja definirajmo vremenski kubični funkcional $\mathcal F_s(B)=\sum_jR_j^{-1}\int a_j(\sigma)W_D(\sigma,s)\operatorname{Re}T(P_jB)\,dpdq$. $\Psi_*=D_B\mathcal F_s(B(s))$. Ako $S_B=(\partial_s+\nu L)B$, diferencijacija triju faktora, $W_D'=\nu\sigma W_D-1_D$ i dvije preostale toplinske stope daju egzaktno
$$
(-\partial_s+\nu L)\Psi_*=
 \sum_j R_j^{-1}1_{D_j}(s)D_B(P_{a_j}\circ P_j)(B(s))-
 D_B^2\mathcal F_s(B(s))[S_B(s)].
$$
Riječ je o svim trima zamjenama. Translacija daje kovarijansu $D^2\mathcal F_s(B)[c\cdot\nabla B]=c\cdot\nabla\Psi_*$. Varijabilni stvarni drift ostavlja komutator i deformaciju, nisu nula.

### 4.2. Poisson, Hessian i puni materijalni trzaj

Za $D_t=\partial_t+u\cdot\nabla$, $A=\nabla u$ (matrica, u ovom odjeljku), $H_p=\nabla^2 p$, vrijedi
$$
(D_t-\nu\Delta)A=-A^2-H_p,\quad Lp=\operatorname{tr}(A^2),
$$
$$
(D_t-\nu\Delta)\operatorname{tr}(A^2)
=-2\operatorname{tr}(A^3)-2\operatorname{tr}(AH_p)
-2\nu\sum_k\operatorname{tr}[(\partial_k A)^2].
$$
Posljednji trag nije nužno Frobeniusov kvadrat. Puni komutatori:
$$
[D_t,L]p=(\Delta u)\cdot\nabla p+2\partial_k u_l\partial_{kl}p,
$$
$$
(D_t-\nu\Delta)H_{p,ij}=\partial_{ij}(D_t-\nu\Delta)p-
 (\partial_{ij}u_l)\partial_l p-(\partial_i u_l)\partial_{lj}p
 -(\partial_j u_l)\partial_{il}p .
$$
$L(D_t-\nu\Delta)p$ dobiva se oduzimanjem prvog komutatora od izraza za $(D_t-\nu\Delta)\operatorname{tr}(A^2)$. Također
$$
D_t g=-\nabla D_t p-A^Tg,\quad
D_t^2u=D_t g+\nu\Delta D_tu-\nu[(\Delta u)\cdot\nabla u+2\partial_k u\cdot\nabla\partial_k u].
$$
Sve je to puni materijalni trzaj, ne zamrznuti gradijent tlaka. Antisimetrični dio A opisuje vrtložnost, simetrični deformaciju; nijedan trag u tim jednadžbama nema univerzalni povoljan predznak. (64) stoga nije automatsko poništenje.

## 5. NOVI ZAJEDNIČKI HESSIANOV DUAL — stvarno deformiranje tlačnog advektora

Ovo je **alternativan dovoljan potpisani napad**, ne tvrdnja da su originalne maske komutirale. U faznom dijelu koristimo cijeli signed $P(B)$ bez pozitivnog σ selektora i bez oštrog reza. To je dopušteno: niska razlika za B iz (23) je najviše $C K_j^{5/2}\|B\|_2G_B$; uz $K_j^{5/2}=O(R_j)$, ∫G_B konačan, i viskozni niski gubitak $K_j^2G_B$ obje normalizirane cijene su sumabilne. (25) daje
$$
y_j(D)+\nu R_j^{-1}\int_D A_B=R_j^{-1}\int_D P(B)+\hbox{sumabilne apsolutne greške}.
$$
Duhamel potpisane potpune kubne trijade zadržava sve tri pozicije i stvarnu toplinsku stopu $\exp(-\nu\sigma(t-s))$. $B(a)=0$; e i stari dio S_* plaćeni su (32), koja vrijedi i bez reza jer $W_D\le1/(\nu\sigma)$, nulti mod ne nosi (23). Koristimo goli kasni advektor $a_b(s)$ iz §4.1. Za $V=H_\tau B$, $\tau=t-s$, kompletni potpisani izvor je
$$
 DP(V)[H_\tau f_{\rm late}],\qquad f_{\rm late}=-\Pi[(a_b\cdot\nabla)B].
$$
Bez grubih selektora toplina faktorizira sva tri faktora.

### 5.1. Egzaktni stres i toplinski komutator

Neka $M_{ij}=\partial_i V_j$, $\mathcal C(M)=-\sum_{kij}M_{kj}M_{ki}M_{ij}$, $Q_{ij}=\partial\mathcal C/\partial M_{ij}$, $P(V)=\int\mathcal C(\nabla V)$ za solenoidalni V. Definiramo $\mathcal A_{lm}=\partial_l\partial_m\Delta^{-1}$, red-0 Riesz. Za opći advektor a, koji ne mora biti solenoidalan,
$$
DP(V)[\Pi(a\cdot\nabla V)]=\int \partial_i a_k\, S^0_{ik},\quad
S^0_{ik}=\sum_jQ_{ij}\partial_k V_j-\delta_{ik}\mathcal C
       -(\sum_{lm}\mathcal A_{lm}Q_{lm})\,\partial_k V_i . \tag{65}
$$
Prvi član je stvarna deformacija, drugi iz $a\cdot\nabla\mathcal C$ i $\operatorname{div}a$, treći iz Lerayeve reakcije jer $\operatorname{div}(a\cdot\nabla V)=\partial_i a_k\partial_kV_i$. Nijedan se ne briše.

$\Pi$ komutira s toplinom, ali arbitrarni a ne. Za toplinsku jezgru K_τ:
$$
\partial_i[H_\tau,a\cdot\nabla]B_m(x)=
\int \partial_iK_\tau(z)[a_k(x-z)-a_k(x)]\,\partial_kB_m(x-z)dz
-\partial_i a_k(x)\partial_k V_m(x).
$$
Pomaknemo Π na svaki red Q, $\bar Q=\Pi_{\rm row}Q$. Koristeći $a(x-z)-a(x)=-\int_0^1 z_l\partial_l a(x-\theta z)d\theta$ i $X=x-\theta z$, komutatorski stres je točno
$$
S^c_{lk}(X)=
-\sum_{im}\int_0^1\int z_l\partial_iK_\tau(z)\,
[\bar Q_{im}(X+\theta z)\partial_kB_m(X-(1-\theta)z)-\bar Q_{im}(X)\partial_kV_m(X)]\,dz\,d\theta .\tag{66}
$$
Drugi član u uglatoj zagradi je rub jer $\int z_l\partial_iK=-\delta_{li}$; tako je vidljivo egzaktno poništenje kad $\tau\to0$ na glatkom prefiksu. Stoga
$$
\boxed{DP(H_\tau B)[H_\tau\Pi(a\cdot\nabla B)]
=\int\nabla a:(S^0+S^c).}\tag{67}
$$
**Neovisni CORE PASS** za indekse, predznake, divergenciju i Π. Kruta translacija čini ∇a=0, ali lokalni kruti vektor ne. Rotation generators dopušteni jedino kao u §7 prethodnog rada; ne uklanjamo Hessianov trag. Potpis je prije modula.

Stvarni grubi upper iz (65),(66) demonstrira gdje staje pokušaj: za $p>1,q=3p/(p-1)$, Hölder, Riesz $L^r$, srednja vrijednost i $\int |z||\nabla K_\tau|\le C$ daju
$$
|DP(H_\tau B)[H_\tau\Pi(a\cdot\nabla B)]|
 \le C_p\|\nabla a\|_p\|\nabla H_\tau B\|_q^2\|\nabla B\|_q.
$$
Za p=2,q=6, $\|\nabla H_\tau B\|_6^2\le C\min(A_B,G_B/(\nu\tau))$. Integracija stvarnog dopuštenog τ prozora daje najviše $C(G_B/\nu)[1+\log_+(\nu(t_{2J}-s)A_B/G_B)]$ (s nulama riješenim prije dijeljenja). Zato kruta amplituda nije izvor; cijena je stvarna deformacija advektora i toplinski komutator. Ali $\nabla a_b$ može biti reda $\sqrt{G_B}$ i ta upper ocjena još daje troškove reda $R_i m_i$ uz logaritme, ne o(J).

### 5.2. Jedan isti Hessian tlaka u oba mehanizma

Stavimo $A_{ik}=\partial_i u_k$ u ovom tenzorskom odjeljku, $g=-\nabla p$. Neka $\mathcal V(s,r)q$ bude puni gradijentni transport: 
$$
(\partial_s+u\cdot\nabla-\nu\Delta)q=-Aq,\qquad q(r)=q_0 .
$$
Za gradijent stvarnog pasivnog odziva $\nabla U(s,r)h=\mathcal V(s,r)\nabla h$, bez skalarnog kontrakcijskog pretpostavljanja za matricu. Dakle
$$
\nabla a_b(s)=-\int_b^s\mathcal V(s,r)H_p(r)\,dr .
$$
Definirajmo stvarni stres $\mathscr T(s)=\sum_jR_j^{-1}\int_{D_j,t\ge s}(S^0+S^c)_{B(s),\tau=t-s}\,dt$. Zbog predznaka $f_{\rm late}=-\Pi(a_b\cdot\nabla B)$ i g, Fubini daje obnovu kao $+\int H_p:\mathcal T_R$, gdje
$$
 \mathcal T_R(r)=\int_{s\ge r}\mathcal V(s,r)^*\mathscr T(s)ds.
$$
Direktni dio (5) s cijelim g na dopuštenim dobima i toplinom na pravoj strani daje nakon prostornog IBP također pozitivan znak:
$$
Q_t(r)=\int_r^t H_{v-r}[b_{t,v}\otimes u(v)]dv,\quad
\mathcal T_D(r)=\sum_j\int_{r+q_jH_j^*}^{r+d_j}1_{D_j'}(t)\ell(t)Q_t(r)dt .
$$
Dakle bez nove energije:
$$
\boxed{J-o(J)+\sum_j \nu R_j^{-1}\int_{D_j} A_B
\le\int_{b_J}^{t_{2J}}\langle H_p,\mathcal T_R+\mathcal T_D\rangle dr .}\tag{68}
$$
Ovdje smo koristili cijeli potpisani put s plaćenim starim izvorom, ne fiksni α, pa je koeficijent jedan. $\mathcal T_R$ rješava $(\mathcal D^*+A^T)\mathcal T_R=\mathscr T$, terminalno 0. Direktno $( -\partial_r-\nu\Delta)Q_t=b_{t,r}\otimes u(r)$, $Q_t(t)=0$. Direktna $\mathcal T_D$ ima taj integralni izvor i dva age-ruba točno kao u §4.1, s Q_t umjesto U*b. Zajednička tenzorska jednadžba u istom operatoru dodaje još $-u\cdot\nabla\mathcal T_D+A^T\mathcal T_D$. Stretching i rubovi nisu mali po definiciji. Asimetrični dio T ne radi izravno na simetrični Hessian, ali može sudjelovati u njegovoj adjungiranoj evoluciji preko A^T.

Poisson i CLMS daju novi obični energetski Hardyjev trošak, **bez ¾D₃**:
$$
Lp=\sum_{ij}\partial_i u_j\partial_j u_i,\quad
\|Lp\|_{\mathcal H^1}\le C\|\nabla u\|_2^2,\quad
\|H_p\|_{\mathcal H^1}\le C Z .
$$
Za fiksni j vektor $(\partial_j u_i)_i$ je dio div-free, a $(\partial_i u_j)_i$ curl-free, oba L². Rieszovi operatori djeluju na Hardyjev prostor. Zato dovoljna gornja ograda postaje
$$
\boxed{\|\mathscr P_H(\mathcal T_R+\mathcal T_D)\|_{L^\infty_r{\rm BMO}_x}=O(J),}\tag{69}
$$
gdje $\mathscr P_H T=\nabla^2\Delta^{-2}\operatorname{divdiv}T$ je Hessian-kompatibilni dio. Tada desna (68) ≤ $CJ\int_{b_J}^{t_{2J}}Z=o(J)$. Koristimo jednu istu energijsku cijenu, ne zbrajamo (51) i (69). Može se također pisati $\langle H_p,T\rangle=\langle u\otimes u,\nabla^2L^{-1}\operatorname{divdiv}T\rangle$. Simetrija Hessiana ne znači da je bez traga; $-\operatorname{tr}H_p=Lp$. Možemo odbaciti samo dvostruko-divergencijski neutralne tenzore u konačnom sparivanju, ne proizvoljno njihov tijek.

**OTVORENO (prva stvarna nedokazana ograda):** univerzalna upper (69) za zajednički tensor stvarne deformacijske memorije, ili (51) za vektorski dual. Sam $\int Z$ mali ne kontrolira amplifikaciju adjungiranog gradijenta. Na prirodnoj brzorastućoj skali gruba direktna Hessianova norma može biti reda R_j, što je konzistentno s energetskim repom 1/R_j. Ne možemo pretpostaviti negativan komutatorski predznak između dvaju tenzora. Energetska/helicitetna neutralnost iz prethodnog rada pripada raw S_*; nije dopuštenje za brisanje selektiranih radova ili projekciju lokalnih maski.

## 6. KONTRATEST — isti fluid istodobno može imati pozitivan direktni tlak i trijadnu obnovu

Koristimo iste dvije šestmodne točne kontrole iz [pressure_triad/exact.py](pressure_triad/exact.py). Na kratkom vremenu od a=0, $w=t g_0+O(t^2)$, $B=t^2 B_2+O(t^3)$, $B_2=-\tfrac12\Pi(u_0\cdot\nabla g_0)$, $S_*=t^3 S_3+O(t^4)$, $S_3=-\Pi(g_0\cdot\nabla B_2)$. Neposredni nemaskirani direktni tlačni rad $\langle b_t,w(t)\rangle = t^2 J_d/\sqrt{2Z_0A_0}+O(t^3)$ s $J_d=-\langle(\omega_0\cdot\nabla)\omega_0,B_2\rangle$. Kompletni obnovljeni signed izvor pod Duhamelom ima u primateljskom času vodeći koeficijent $t^8 J_R/8$, $J_R=DP(B_2)[S_3]$. Egzaktna racionalna konvolucija (ne odrezani Galerkinov Taylor) daje:

| polje | P(u₀) | J_d | J_R |
|---|---:|---:|---:|
|1|3/4|39467/3600|17750559281519150188787/61579862230887000000|
|2|9/4|−4171/1200|34557513409450500639727/1126031766507648000000|

[Reproducer](pressure_triad/joint_dual_signs_exact.py); roditeljski BigInt racionalni račun dao je iste vrijednosti. Dakle jedno polje ima **oba** pozitivna, drugo suprotne predznake. Skaliranjem amplitude fiksnog glatkog podatka postižemo $Y(0)>0$, pa je ℓ>0 i potpis direktnog radnog integrala istovjetan na dovoljno malim pozitivnim primateljskim intervalima. Mogu biti disjunktni D i D' iste konačne povijesti. R³ uski realni Schwartz Fourier paketi iz §7 polazišta prenose stroge predznake; za J_d to je homogeni stupanj 5 i isti pozitivni faktor konvolucije. Međufrekvencijski nulti centri za solenoidalne advektore imaju O(ε) izvod. Dakle nije dopušteno pretpostaviti univerzalno suprotan trenutni predznak. Ovo nije test jakosnih maski (14),(35), uvjeta daljnjeg rasta, niti dokaz predznaka križne norme duala ili beskonačne regeneracije. Raniji oba egzaktna predznaka i 20 udvostručenja ostaju.

**Sažetak statusa:** (55)–(62) DOKAZANO, A-ovo zajedničko vrijeme DOKAZANO, B uvjeti (63) NUŽNI, stvarni spektralni srednji pojas DOKAZAN; adjungirana evolucija i (65)–(68) DOKAZANO na glatkim prefiksima s točno opisanim uklanjanjima, (69) OPEN. Predloženo automatsko antikonstruktivno djelovanje OPOVRGNUTO samo za nemaskirani kratki rad. Ništa nije promijenilo GLOBAL REGULARITY — OPEN; ¾D₃ netaknuto.


**Završni neovisni CORE audit:** §2.3 blokovski udio i stari izvor, §3.2 spektralna kapa, §4–5 potpisani stres i oba adjungirana predznaka, te §6 Taylor/R³ prijenos prošli su provjeru. [Stvarni neovisni NEMESIS, 8 kontrola](MIDDLE_CORE_JOINT_PRESSURE_DUAL_NEMESIS.md); algebrajska zatvaranja, prostorni REFINE i negativni ishodi zadržani.
