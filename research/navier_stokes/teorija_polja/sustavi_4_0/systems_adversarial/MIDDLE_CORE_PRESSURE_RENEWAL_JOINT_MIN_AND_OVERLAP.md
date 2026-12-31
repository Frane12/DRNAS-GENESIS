# DRNAS — napad na (33): zajednički minimum, prostorni preklop i isti tlak

**GLOBAL REGULARITY — OPEN. ¾D₃ netaknuto.** Polazište: [43b0a7f5, (20), (25), (31)–(39)](MIDDLE_CORE_PRESSURE_TRIAD_RENEWAL.md), [uži tlačni saldo (14)–(19a)](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md) i [prethodna blokovska lema](MIDDLE_CORE_SIGMA_PHASE_PRESSURE_COMMON_BLOCK_GATE.md). Svi zaključci na jednom stvarnom glatkom prefiksu neforsirane 3DNS na R³. Ne uvodimo nove rezerve.

## 1. CORE: neovisna provjera i precizna dihotomija

Oznake su iz polazišta: $E=\|u\|_2^2/2$, $Z=\|\nabla u\|_2^2/2$, $A=\|\Delta u\|_2^2$, $Y=Z'=P-\nu A$, $R_j=2^jZ(a)$, $I_j=[t_j,t_{j+1})$ prvi potpuni dosezi, $m_j=\int_{I_j}Z$, $X_j=R_jm_j/\nu^3$, $H_j^*=\nu^3/R_j^2$, $\ell_j^*=\nu^2/R_j$. Za hipotetski konačni slom $t_j\uparrow T_*$, $\sum m_j\le E(a)/(2\nu)$.

CORE je neovisno potvrdio (20),(23)–(39), uključujući stvarni rub $-\int_{I_j}Y=-R_j$ u (20), maksimalni izbor (25), dijagonalni kasniji početak, BMO/div–curl u (31), sve tri pozicije u (32), geometrijski zbroj $2$ i odsječak (35)–(36). (33) slijedi za kasni niz, ali ne na proizvoljnom konačnom broju ranih rekorda. Fiksni mali prag $\alpha$ daje jednoliko malu, **ne** sumabilnu grešku po rekordu, pa ne smijemo prenijeti egzaktni koeficijent jedan iz (30)/(39). Na nultom nazivniku ne dijelimo; pozitivan primljeni rad uz nulti izvor daje izravnu kontradikciju samo kad su ostale greške dovoljno male.

Dihotomija je iscrpna: A) $\sup_j X_j<\infty$; B) $\sup_j X_j=\infty$, uključujući proizvoljne oscilacije. Ona nije klasifikacija po pojedinačnim trenucima ili pretpostavljenim skalama.

## 2. A: gotovo viskozno uravnotežen rast doista postaje zanemariv

Iz $Y+(\nu/2)A\le C\nu^{-3} Z^3$ i (20) imamo $\int_{I_j} A/R_j^2\le C m_j/\nu^4$ na potpunom rekordu. Za $N_j(\varepsilon)=\{0<Y\le\varepsilon\nu A\}\cap\Theta_j$ slijedi
$$
\boxed{y_j(N_j(\varepsilon))=\frac1{R_j}\int_{N_j}Y
 \le C\varepsilon X_j.}\tag{40}
$$
Dakle u A za bilo koji $\varepsilon_j\to0$ gotovo ravnotežni dio nosi o(1) prirasta. U B treba $\varepsilon_jX_j\to0$ ili stvarnu bolju ogradu, ne samo $\varepsilon_j\to0$.

Iz (34) i $X_j\le M$ slijede $c_MR_j\le Z\le2R_j$ **na cijelom** $I_j$, uključujući povrate, te $cH_j^*\le |I_j|\le C_M H_j^*$. Na fronti vrijedi $Y\le C R_j^3/\nu^3$; dio $0<Y\le\eta R_j^3/\nu^3$ nosi najviše $C_M\eta$ prirasta. Također iz $P\le\|u\|_\infty\sqrt{2ZA}$ i optimizacije $P-\nu A$ slijedi $Y\le Z\|u\|_\infty^2/(2\nu)$: dio $\|u\|_\infty\le\beta R_j/\nu$ nosi najviše $\beta^2 X_j/2$.

Odaberimo fiksne male $\eta,\varepsilon>0$ i
$$
D_j=\Theta_j\cap\{Y>\eta R_j^3/\nu^3,\quad Y>\varepsilon\nu A\}.
$$
Za dovoljno kasne $j$ vrijedi $y_j(D_j)\ge\delta>0$ (može se zadržati proizvoljno blizu 1 smanjenjem pragova), i $|D_j|\ge c_\delta H_j^*$. Na tim **istim trenucima**
$$
Y\asymp R_j^3/\nu^3,\qquad A\asymp R_j^3/\nu^4,\qquad
h,x\asymp R_j/\nu,\quad h-x\ge\varepsilon x. \tag{41}
$$
Ovdje $h=P/\sqrt{2ZA}$, $x=\nu\sqrt{A/(2Z)}$ iz (2) tlačnog izvoda. Za donju ogradu $h$ koristimo $Y\le Zh^2/(2\nu)$; za gornju $h$ koristimo $\|b_t\|_1\le C$, $\|u\|_\infty\le CR_j/\nu$. Iz $Y=(2Z/\nu)x(h-x)$ dobivamo donju ogradu $x$; gornja je iz viskozne pozitivnosti. Nema singularne podjele na nuli. Za visoko polje $v=P_j u$, $|Y-Q(v)|\le CR_j Z=o(R_j^3/\nu^3)$, stoga $Q(v)\ge cR_j^3/\nu^3$ na $D_j$ za kasne j. Visoki Gram i optmizacija daju $\beta_{\rm Gram}a_0\ge c$ ondje, a integrirani (19a) fazni gornji test na $D_j$ sili $\tau_{D_j}\ge c$ jer $\int_{D_j}G^3\le C R_j^2m_j$. To nije tvrdnja o istoj trenutnoj fazi svih trojki.

### 2.1. Tlak mora doći na istoj fronti iz kratkog prozora

U (4) tlačnog rada uzmimo $r=t_{j-L}$, fiksni veliki L ovisan o $\eta,M$. Stari dio $|\langle b_t,U(t,r)u(r)\rangle|\le C2^{-L}R_j/\nu\le h/8$ na $D_j$. Za $t\in D_j$ i $\tau=t-s<q H_j^*$, (6) i $\|\nabla p(s)\|_{3/2}\le CZ(s)$ daju grešku $\le C q^{3/4}x\le h/8$ s fiksnim malim q. Preostala dob je najviše $C_LH_j^*$. Za dio $|\nabla p(s,z)|\le\kappa R_j^3/\nu^4$ ista kompenzirana jezgra $K=U(t,s)^*b_t-H_{t-s}b_t$ zadovoljava $\|K\|_1\le C$, pa je taj dio $\le C\kappa C_LR_j/\nu\le h/8$. Izabiremo $\kappa$ nakon L i q. Preostali potpisani integral stoga zadovoljava
$$
\boxed{\mathcal P_j^A(t)=-
 \int_{\substack{r\le s\le t\\qH_j^*\le t-s\le C_L H_j^*}}
 \int_{|\nabla p(s,z)|>\kappa R_j^3/\nu^4}
 \nabla p(s,z)\cdot K(t,s,z)\,dz\,ds
 \ \ge h(t)/2\ge cR_j/\nu,\quad t\in D_j.}\tag{42}
$$
Ne uzima se pozitivan dio pojedinog izvora. Na kasnom repu maska je sadržana u široj maski (14), jer $q_j\to0$, $d_j/H_j^*\to\infty$ i njezin prag na ovoj dobi je o($R_j^3/\nu^4$). Uz (5), kruti transport sam ne može stvoriti adjungiranu divergenciju. Iz $\|\nabla p(s)\|_{3/2}\le CR_j$ proizlazi da prostorni presjeci jakog tlaka imaju volumen $\le C(\ell_j^*)^3$.

### 2.2. Ista primateljska vremena zahtijevaju obnovu sva tri mjesta

U (31)–(38) koristimo fiksni mali $\alpha$ s greškom (36) manjom od $\delta/8$. Odbacivanje izvornih $i<j-L'$ košta manje od $\delta/8$ za fiksni dovoljno veliki $L'$, jer u A $\sqrt{p_i H_i}$ je omeđen. Iz (25),(32),(36) na upravo $D_j$ mora ostati pozitivna primljena masa najmanje $c_\delta$, nakon svih negativnih izvora i grupiranja po $\sigma$, čak i uz gubitak $V_j(D_j)$. Odatle $\chi_j^{+,{\rm recent}}(D_j)\ge c>0$. Nije dopušteno zamijeniti $\chi$ zasebnim modulima trojki niti tvrdnjom da su sve pozitivne.

Definirajmo stvarni bez-krutog-prijenosa trošak
$$
p_i^\#=\int_{I_i}\inf_{c\in\mathbb R^3}\|f^+(s)-\textstyle\sum_a c_a\partial_a B(s)\|_2^2\,ds .
$$
Potpuna trijada je neutralna prema svim konstantnim c, pa nakon ove minimizacije primljeni rad ostaje **isti**. U barem jednom $i\in[j-L',j]$ iz (32), $H_i\le C\nu^{-2}m_i\le C\nu/R_i$ slijedi $p_i^\#\ge c\nu R_i$. Po (37) i $\|v_i^+\|_\infty\le CR_i/\nu$:
$$
\int_{I_i}\int_{\Omega_i(s)}|\nabla B(s,x)|^2\,dx\,ds\ge c\nu^3/R_i,\quad
\Omega_i(s)=\{|w_i^+(s)|>V_i^*\}. \tag{43}
$$
Iz $\|g\|_{3/2}\le CR_i$ (ovdje $g=-\nabla p$) i L^{3/2} kontrakcije U u prozoru $C_LH_i^*$, $\|w_i^+\|_{3/2}\le C\nu^3/R_i$. Budući da $V_i^*\asymp R_i/\nu$, $|\Omega_i|\le C(\ell_i^*)^3$. Stari $\Pi z_a$ ima jednoliko omeđenu $G_o$ iz (22), pa $\int_{I_i}G_o\le C H_i^*=o(\nu^3/R_i)$; (43) daje istu donju ogradu, s promijenjenom konstantom, za $\nabla u$. Lokalno zaglađivanje pod dostignutim rekordom (10) iz zajedničkog bloka daje $\|\nabla u\|_6^2\le C R_i^3/\nu^4$. Stoga na podskupu izvornih vremena duljine $\ge c H_i^*$ istodobno vrijedi
$$
c(\ell_i^*)^3\le|\Omega_i(s)|\le C(\ell_i^*)^3,\qquad
\int_{\Omega_i(s)}|\nabla u|^2\ge cR_i . \tag{44}
$$
Dokaz: ukupni integral je reda $R_iH_i^*$, točkasti integral je najviše $C R_i$ po Hölderu i gornjoj ogradi volumena; izdvajanje ispod malog praga ostavlja pozitivnu vremensku mjeru. Donji volumen slijedi iz iste Hölderove ograde. Ovo je stvarno prostorno preklapanje, ne samo odvojeni maksimumi. Izvorni i primateljski prozori nisu identični niti smo dokazali da dvije tlačne maske imaju identične točke. (42),(43),(44) zajedno isključuju priču o koherenciji na fronti bez jake deformacije u nedavnom stvarnom prostornom području.

Dodatno $\|\nabla p\|_6\le C R_i^{5/2}/\nu^3$ u nedavnom prozoru po $\|u\|_\infty\|\nabla u\|_6$ i Rieszovim operatorima. Na vremenima iz (44), $\|w_i^+\|_6\ge c\sqrt{R_i}$. Minkowski i L6 kontrakcija kroz prozor $C_LH_i^*$ zahtijevaju izvorni maskirani tlak L6 reda $R_i^{5/2}/\nu^3$ na izvornoj vremenskoj mjeri $\ge cH_i^*$. Gornja ograda $\|g\|_\infty$ i donja L6 norma daju i donji volumen jakog izvora reda $(\ell_i^*)^3$ na tim izvornim vremenima. Ni ovaj rezultat ne daje nemogućnost. Na prirodnoj skali $\ell_i^*$ obična cijena energije po rekordu je reda $\nu^4/R_i$ i može biti geometrijski sumabilna. U A preostaje zabraniti beskonačnu obnovu stvarnog usmjerenog preklopa i koherencije. Sam Type-I red $Z(t)\asymp (T_*-t)^{-1/2}$ nije regularnost; usp. [Albritton–Barker, local Type I and Liouville theorems](https://arxiv.org/abs/1811.00502), bez primjene njihove dodatne kritične norme koju nismo dokazali.

## 3. B: prostorni preklop bez krutog transporta i rijetke iznimke

Zapišimo $M(s,x)=(\nabla B)^T\nabla B$ (indeksi u prostornim smjerovima). Za stvarni $f^+=-\Pi[(v_i^+\cdot\nabla)B]$ prije projekcije vrijedi
$$
\begin{aligned}
p_i^\#&\le\int_{I_i}\inf_c\int(v_i^+-c)^T M(s,x)(v_i^+-c)\,dx\,ds\\
&\le\int_{I_i}\frac1{2G_B}\iint|v_i^+(x)-v_i^+(z)|^2
               |\nabla B(x)|^2 |\nabla B(z)|^2\,dx\,dz\,ds .\tag{45}
\end{aligned}
$$
Pri $G_B=0$ stavimo nulu. Prvi infimum je stvarno tenzorski anizotropan; matrica $\int M$ i pseudoinverz rješavaju najmanje kvadrate, uključujući degeneraciju. Drugi red koristi samo izvodljivi skalarni ponderirani prostorni prosjek c i identitet varijance. To nije poistovjećenje norme s tom gornjom ogradom. Za stvarni projicirani izvor analogno koristimo Gram $\langle\partial_a B,\partial_b B\rangle$ i $\langle f^+,\partial_a B\rangle$. Nemamo proizvoljan prostorno različiti c: svi izvodi poništavaju samo isti kruti transport jer $p+q+k=0$. Sva tri mjesta obnove ostaju zajedno.

Za $\widehat p_j^\#=\sum_{i\le j}2^{i-j}p_i^\#$ vrijedi $p_i^\#\le C R_i^2m_i/\nu^2$, pa je stari kvadratni dio
$$
 \sum_{i\le j/3-L\log_2(2+j)}2^{i-j}p_i^\#
 \le C(2+j)^{-3L}\sum_i m_i .\tag{46}
$$
Za $L>1/3$ ta gornja ograda je sumabilna, bez ograničenja X. Još jače za stvarni potpisani primljeni rad prije kvadrata po (32),(34), $\sqrt{p_i^\# H_i}\le C R_i m_i$, pa $\sum_{i\le j/2-L\log_2(2+j)}2^{i-j}\sqrt{p_i^\#H_i}\le C(2+j)^{-2L}\sum m_i$. Za $L>1/2$ ovaj dio je sumabilan. Time se i u B stari izolirani visoki rad plaća jednom. Ne radi se o smjeni svjedoka između razina.

Nije dovoljan argument da su iznimke rijetke. Kontratest **relaksiranog niza, ne NS**: $m_i\asymp2^{-i}$ redovito, s dodatkom $k^{-2}$ na $i=2^k$. $\sum m_i<\infty$, X je ograničen izvan rijetkih mjesta, ali $\overline X_j\gtrsim 2^{2i-j}/k^2$ nakon takvog i, a dopuštena gruba cijena $R_i^2m_i$ doprinosi $\widehat p_j$ reda $2^{3i-j}/k^2$. Nisu dokazani stvarni tlak ni koherencija tog modela. Samo pokazuje zašto se oscilatorna grana ne može eliminirati prebrojavanjem skokova. Za stvarni W, (33) implicira da na svakom skupu $W_j\le C(1+j)\log(2+j)$ njegova harmonijsko-logaritamska mjera mora biti konačna. Na disjunktnim blokovima čak i podskup indeksa pozitivne gustoće s $\sum W_j=O(J^2)$ daje kontradikciju; skupi indeksi izvan tog podskupa ne mogu to poništiti.

### 3.1. Lokalizacija stvarnog transporta, bez zanemarivanja difuzije

Za svaki stvarni $U(s,s-\tau)$ koristimo očekivanje s difuzijom unatrag, $dX_v=-u(s-v,X_v)dv+\sqrt{2\nu}\,dW_v$. Itoova formula za rješenje pasivne jednadžbe daje reprezentaciju. Prostorno konstantni c(v) samo pomiče središte za $-\int c$; rezidualni drift je omeđen s $\int\|u-c\|_\infty$. Gaussov rep stoga daje vjerojatnost najviše $C e^{-c_1 D^2}$ izvan kugle polumjera
$$
 \int_{s-\tau}^s\|u(v)-c(v)\|_\infty\,dv+D\sqrt{\nu\tau}
$$
oko tog pomaknutog središta. U **već odabranom** maskiranom tlaku $w_i^+$ možemo ograničiti integral na takvu kuglu, za svaki primatelj (s,x), s greškom $\le C (R_i^3/\nu^4)d_i^* e^{-c_1D_i^2}$. Odaberemo $D_i^2\ge C[1+\log_+(R_i^3 d_i^*/(\nu^4\eta V_i^*))+\log_+(1/\eta)]$ ($0<\eta<1$, konstanta dovoljno velika). Tada je pogreška $\le\eta V_i^*$. Zadržimo **originalni** indikator $\Omega_i(s)$, ne ponovno odabrani support. Pogreška izvora ima $p_i({\rm diff})\le\eta^2(V_i^*)^2\int G_B$, pa (32),(34) daju $\mathcal L_j({\rm diff})\le C\eta\sum_{i\le j}2^{i-j}\alpha_i$. U grani A s fiksnim malim $\alpha$ i kraćom dobi iz (38) radius je $O(\ell_i^*)$; u B zadržavamo stvarnu dob i drift, ne namećemo prirodnu skalu A. Ovo je kontrolirano prostorno suženje evaluacije stvarnog propagatora; nismo lokalizirali ne-lokalnu Lerayevu projekciju niti proglasili kuglu determinističkom materijalnom putanjom.

## 4. Jači zajednički blok: minimum ISTIH dvaju troškova

Na istom proizvoljnom mjerljivom $D\subset\Theta_j$ neka
$$
 \mu_j=2\nu m_j/E(a),\quad F_j(D)=C_j^{\rm phase}(D)/\mu_j,\quad
 d_j(D)=(1-B_j^p(\Theta_j\setminus D))_+,\quad
 W_j(D)=\frac{\chi_j(D)^2\widehat p_j^\#}{\nu^2(1+V_j(D))^2}.
$$
Za $S_*$ možemo definirati $p_i^\#$ točno kao za $f^+$; kod nultog izvora $W=0$. (19a) daje uniformno $d\le y+e_j$ sa $\sum e_j<\infty$, kao i $y\le C\mu_j(1+F)$. Iz (25),(31),(32), nakon grupiranja po $\sigma$, $y+V\le C(1+V)\sqrt{W\widehat H_j}+\delta_j$. Za $S_*$ greške $\delta_j$ sumabilne; za $f^+$ sa sumabilnim $\alpha_i$ također. Za fiksni mali $\alpha$ dodatna greška $\le C\alpha$ nije sumabilna. Definiramo $a_j(D)=(d_j(D)-e_j-\delta_j)_+$. Tada $a\le y\le1$ i $a\le(y-\delta_j)_+\le C\sqrt{W\widehat H_j}$ jer $V\ge0$. Tako
$$
\boxed{\sum_j\sup_{D\subset\Theta_j}
 \frac{a_j(D)^2}{1+\min\{F_j(D),W_j(D)\}}<\infty .}\tag{47}
$$
Dokažimo: $a^2/(1+F)\le a/(1+F)\le C\mu_j$; $a^2/(1+W)\le C\widehat H_j$; količnik s minimumom je maksimum ta dva količnika. $\sum\widehat H_j\le2\sum H_i<\infty$ i $\sum\mu_j\le1$. CORE neovisno potvrdio svaki prijelaz. Za fiksni $\alpha$ (47) ostaje točan s $\delta_j$ koja uključuje $C\alpha$; taj član ne izostavljamo.

Na disjunktnim dyadičkim blokovima $J\le j<2J$ i za **iste** $D_j$ vrijedi
$$
(\sum a_j)^2\le
\Big(\sum \sup_D\frac{a_j(D)^2}{1+\min(F_j(D),W_j(D))}\Big)
\Big(J+\sum\min(F_j(D_j),W_j(D_j))\Big). \tag{48}
$$
Prvi faktor teži nuli. Dovoljno je na beskonačno mnogo blokova dokazati $\sum d_j\ge\delta_0J$ i $\sum\min(F_j,W_j)\le C J^2$, čak ako se jeftiniji test mijenja iz rekorda u rekord. Za $f^+$ odaberemo fiksni $\alpha$ tako da $C\alpha<\delta_0/4$; tada $\sum a_j\ge\delta_0J/2$ kasno. U suprotnom hipotetski singularni niz s pozitivnim prosječnim deficitom mora imati superkvadratni zbroj **minimuma**. Ne tvrdimo da je gornja ograda već izvedena. (33) je poseban test na cijeloj fronti, a (47) omogućuje istovremenu podjelu istih primatelja. Nema dvostrukog trošenja energije ili viskoznosti.

## 5. Zajednički tlak prije uzimanja modula

Za svaki $D_j$ i kompletnu obnovu $f^+$ izaberemo mjerljivi $\sigma$-selektor 0/1 pozitivne gustoće stvarne potpisane mjere $X_{*,j}$, nakon svih vremenskih izvora. Ako stari dio prvo uklonimo, biramo selektor preostale mjere; promjena rada omeđena je već procijenjenim starim dijelom. Linearni solenoidalni test $\Psi_*(s)$ je Rieszov reprezentant zbroja svih triju zamjena iz (28) s istim fiksnim rezovima, $W_D(\sigma,s)/R_j$ i tim selektorom. U glatkom konačnom bloku norma je konačna iz (32); bez promjene stvarnih faktora. $\langle\partial_aB,\Psi_*\rangle=0$ za svaki a, zbog potpunih trijada. Zadržimo originalnu masku $\Omega_i$ i dobno-jakosnu masku
$$
M_i(s,r,x)=1_{\{q_i^*\le s-r\le d_i^*\}}1_{\{|g(r,x)|>V_i^*/[L_i^*(s-r)]\}} .
$$
Za $s\in I_i$ stavimo $L_i(s,x)=-1_{\Omega_i(s)}(\nabla B)^T\Psi_*(s,x)$. Točan Fubini, uz $g=-\nabla p$, daje
$$
\int\langle f^+,\Psi_*\rangle ds
 =\int\langle g(r),\Xi_{\rm renew}(r)\rangle dr,\qquad
\Xi_{\rm renew}(r)=\sum_i\int_{s\in I_i,\ s\ge r} M_i(s,r)U(s,r)^*L_i(s)\,ds . \tag{49}
$$
U (49) $M_i$ množi **nakon** adjungiranog transporta; u izvornoj formuli množi g prije U. Ne projiciramo maskirani g kao da je gradijent. Za komplement $D_j'=\Theta_j\setminus D_j$ iz (14),(16) dobivamo $\Xi_{\rm dir}(r)=\sum_j\int_{D_j',t\ge r}\ell(t)M_j^p(t,r)K(t,r)\,dt$ s već kompenziranim tlačnim kernelom i pravim predznakom za g. Ovdje $\ell=Y/(R_jh)$, ne prostorna duljina $\ell_j^*$. Uniformna greška u (16) vrijedi za podskupove jer dokaz kontrolira apsolutni integral izbačenih članova.

Na bloku $J\le j<2J$ odbacimo fazne izvore $i<\lfloor J/4\rfloor$ uz ukupnu grešku $\le CJ2^{-J/2}\sum m_i$ iz (46) prije kvadrata. Za fiksni mali $\alpha$, $d_i^*\to0$ jer $m_i\to0$, pa sve izvorišne dobi preostalih članova leže nakon $b_J\uparrow T_*$ (uzeti barem minimum $t_{\lfloor J/4\rfloor}-\sup_{i\ge\lfloor J/4\rfloor}d_i^*$ i $t_J-\sup_{j\ge J}d_j$, odrezano na a; po potrebi monotoni donji omotač). Iz (25),(32),(36),(16) slijedi
$$
(1-C\alpha)J-o(J)+\sum_{j=J}^{2J-1}V_j(D_j)
 \le \int_{b_J}^{t_{2J}}\langle g,\Xi_{\rm renew}+\Xi_{\rm dir}\rangle\,dr . \tag{50}
$$
Nema nove energije: na primateljskim faznim vremenima viskoznost je oduzeta jednom, tlačni dio na komplementu je već neto Y. Nakon sastavljanja svih maski može se primijeniti gradijentna projekcija na cijeli dual. Iz $\int_{b_J}^{t_{2J}}\|g\|_{3/2}\le C\int_{b_J}^{t_{2J}}Z\to0$ slijedi nužnost
$$
\boxed{\|\Xi_{\rm renew}+\Xi_{\rm dir}\|_{L^\infty_r L^3_x}/J\longrightarrow\infty}\tag{51}
$$
za fiksni dovoljno mali $\alpha$ na hipotetskom singularnom repu. O(J) na beskonačno mnogo blokova bi bila dovoljna kontradikcija. Ako norma nije konačna, nužna tvrdnja ostaje trivijalna, ne dokaz. (51) zahtijeva **jedan** isti gradijent tlaka u dva mehanizma, a ne neovisne maksimume ili zbroj apsolutnih izvora.

Varijanta bez jakosnih maski: za fiksni regularni b prepišemo $w(s)=U(s,b)w(b)+\int_b^s U(s,r)g(r)dr$. Stari dio $-\Pi[(U(s,b)w(b)\cdot\nabla)B]$ za $s\ge b$ je u L²_tL²_x po principu maksimuma i $\int G_B<\infty$; prije b stvarni $S_*$ je također u toj klasi. (32) ga apsolutno plaća za sve primatelje. Dijagonalno možemo birati $b_J\uparrow T_*$ dovoljno sporo, uz $b_J\le t_{\lfloor J/4\rfloor}$ i izostavljenu cijenu o(J). Direktni tlačni dio zadržava samo nužne dobi iz (14), odbačeni slabi dio je jednoliko plaćen. Tada se obnova u (49) svodi na $-\int_{s\ge r}U(s,r)^*[(\nabla B)^T\Psi_*(s)]ds$ i $\int(\nabla B)^T\Psi_*=0$ prije U* po krutom poništenju (ne tvrdimo divergencijsku nulu). Svi tlakovi dolaze iz istog kasnog repa. Ograda (51) ostaje otvorena i za ovu verziju.

**Prva nedokazana nejednakost.** Nije (40), niti (42)–(50). U A nismo dokazali da se ne može ponavljati istodobna usmjerena prostorna obnova tlaka, gradijenta i pozitivne koherencije na skali $(\ell_j^*,H_j^*)$. U B nismo dokazali da (45) i stvarno potpisano poništavanje daju $\sum1/W_j=\infty$, niti (48) blokovski minimum ili (51) gornju normu. Pozitivni i negativni egzaktni predznaci iz prethodnog rada ostaju. Jedan fluid, ista evolucija, svi negativni povrati uključeni.

## 6. Jači test koji radi na SVAKOM izvornom rekordu, ne samo u kohorti

**DOKAZANO, neovisni CORE PASS.** Fiksirajmo mali konstantni $\alpha$ iz (35)–(37). U obje grane, s proizvoljnim povratima, iz $B=u-\Pi z_a$ i (22) slijedi
$$
\frac{G_B(t_{i+1})-G_B(t_i)}{2R_i}=1+O(R_i^{-1/2}) .
$$
Stari $G_{\Pi z_a}$ jednoliko je omeđen. Testiramo stvarnu (31) s $LB$ na cijelom $I_i$:
$$
\tfrac12 G_B'+\nu A_B=\langle f_i^++(S_*-f_i^+)+e,LB\rangle.
$$
Iz (35) imamo $p_i(S_*-f_i^+)\le C\alpha^2\nu^4/m_i$. Dvaput Young s po $\nu A_B/4$ (unutar iste $\nu A_B$), $\sum p_i(e)<\infty$ i $X_i\ge c$ iz (34) daju
$$
\begin{aligned}
 \frac1{R_i}\int_{I_i}\langle f_i^+,LB\rangle
 &\ge 1+O(R_i^{-1/2})+\frac12 V_i^B
     -\frac{C\alpha^2}{X_i}-\frac{C p_i(e)}{\nu R_i}\\
 &\ge c_0+\tfrac12 V_i^B,\qquad
 V_i^B=\frac{\nu}{R_i}\int_{I_i} A_B . \tag{52}
\end{aligned}
$$
Na kasnom repu je $c_0>0$ (fiksni dovoljno mali $\alpha$). $V_i^B>0$, inače već (52) daje kontradikciju. Potpis je ovdje stvarni **izvorni** potpis kroz cijeli rekord, ne apsolutni modul pojedine zone. Kruti pomak je neutralan i za $\langle LB,c\cdot\nabla B\rangle$. Stoga primjenom Cauchyja na isti stvarni rad ostaje
$$
\boxed{p_i^\#\ge \nu R_i\frac{(c_0+V_i^B/2)^2}{V_i^B}\ge 2c_0\nu R_i,\quad\text{svaki dovoljno kasni }i.}\tag{53}
$$
Nema potrebe za pretpostavkom bounded X ni za pronalaženjem samo jednog dovoljno skupog izvora u kohorti. U (43) možemo stoga zamijeniti "barem jednom i" uvjetom "svaki dovoljno kasni i"; (44) i kratke dobi i dalje zahtijevaju A. Za B prostorna/gradijentna popunjenost (43) relativno prema $m_i$ smije biti reda samo $1/X_i$. Izvorni $V_i^B$ nije $V_i(D)$; razlika prema cijelom visokom rezu $V_i(I_i)$ je najviše $C\nu K_i^2m_i/R_i$ i sumabilna.

U kombinaciji s §6.3 polazišta, na primateljskim skupovima $y_j(D_j)\ge\delta>0$ i uz dovoljno mali fiksni $\alpha$ ovisan o $\delta$, imamo $(1+V_j(D_j))\le C_\delta\chi_j^+(D_j)\overline X_j$ gdje $\overline X_j=\sum_{i\le j}2^{i-j}X_i$. Dakle iz $\widehat p_j^\#\ge p_j^\#$:
$$
\boxed{W_j(D_j)\ge c_{\nu,\delta}\frac{R_j}{\overline X_j^2}.}\tag{54}
$$
Skrivena konstanta uključuje $\nu^{-1}$ prema definiciji W s nazivnikom $\nu^2$. Ovo objašnjava zašto dokaz jeftinog W na ograničenim kohortama **ne može** doći od obične energije: na hipotetskoj singularnoj putanji W tamo nužno raste geometrijski. Jeftin $W_j\le C(1+j)\log(2+j)$ može se dogoditi samo kada $\overline X_j\gtrsim\sqrt{R_j/[(1+j)\log(2+j)]}$. Nije pokazano da su te skupe kohorte nemoguće. (53) je donja ograda, **ne** dokaz divergencije recipročnog zbroja (33).

Za puni $S_*$, prije jakosnog reza, apsolutni ukupni kinetički i helicitetni rad izvora su konačni:
$$
\langle B,S_*\rangle=-\tfrac12\int |B|^2\operatorname{div}z,\quad
|\langle B,S_*\rangle|\le C\|\nabla z\|_2\|B\|_4^2,\quad
|\langle\operatorname{curl}B,S_*\rangle|\le C\|l\|_{\rm BMO}G_B .
$$
Prvo je integrabilno preko $\sup G_z$, $\sup E_B$, $\int G_B$ i konačnog T; drugo preko CLMS jer je $l=-(I-\Pi)z$, a $\omega_B\cdot\nabla B_i$ div–curl. U helicitetu je $\omega_{B,j}\partial_iB_j=\omega_{B,j}\partial_jB_i$. U (52) za raw $S_*$ možemo zato zamijeniti $LB$ s $(L-a_i I-b_i\operatorname{curl})B$ uz apsolutno sumabilnu grešku normaliziranog rada ako $|a_i|+|b_i|\le C_{\rm data} R_i$. Time se dobiva zakrivljenost prema dvjema neutralnostima, ne pravo na brisanje tih dvaju izvora iz nelinearnog ciklusa (28). Rez $f^+$ općenito remeti neutralnosti.

## 7. Kontinuirana rotacija kao još jedna egzaktna neutralnost nakon grupiranja

**DOKAZANO uvjetno na domenu generatora, neovisni CORE PASS.** Za antisimetričnu matricu $\Omega$, $B_\theta(x)=e^{-\theta\Omega}B(e^{\theta\Omega}x)$ je solenoidalan. Na R³ radialni rez P_j i L komutiraju s tom rotacijom, a $\sigma=|p|^2+|q|^2+|k|^2$, potpuni dot/cross ciklus i Lebesgueova mjera su invarijantni pri zajedničkoj SO(3) rotaciji. Stoga za generator
$$
G_\Omega B=((\Omega x)\cdot\nabla)B-\Omega B
$$
s $G_\Omega B\in L^2$ u domeni rotacije ($x\nabla B\in L^2$ je dovoljan uvjet), tri zamjene u $\sigma$-potisku imaju zbroj nula kao mjera. To vrijedi za $W_D(\sigma,s)$ jer ovisi samo o $\sigma$. Deriviranje možemo opravdati konvergencijom razlike količnika u L², ostalih rotiranih faktora u H² i ponderiranom trilinearnom ogradom iz (32). Također $\langle G_\Omega B,LB\rangle=0$ iz invarijantnosti G_B; (52)–(53) ostaju ako se uklone i dopuštene rotacije.

Za obnovu definiramo novu grupiranu nazivničku normu
$$
\mathcal L_j^\sigma(f,D)=R_j^{-1}\int ds\int W_D(\sigma,s)
       |\,\sigma_\#\operatorname{Re}\mathcal J_{j,f}(s)\,|(d\sigma).
$$
Ona je najviše $\mathcal L_j(f,D)$. Ispravan novi $\chi^\sigma$ je pozitivna primljena masa podijeljena s $R_j\mathcal L_j^\sigma$, ne stari negrupirani omjer. Rotacije i translacije ne mijenjaju ni brojnik ni grupirani nazivnik, pa u (32) možemo koristiti normu izvora nakon projekcije na ortogonalni komplement dozvoljenih generatora (mjerljiva Gramova pseudoinverzija). U (47) možemo dodati tu novu cijenu u minimum; sama $\chi^\sigma$ se ne mora smanjiti, zato ne tvrdimo da je svaki produkt automatski oštriji. Bez L² domene ne uklanjamo rotacije. Rezultat se **ne** odnosi na (39), kutne podskupove ni proizvoljne kontinuirane rotacije periodičke diskretne mreže.

## 8. Dodatne norme jednog kasnog tlaka

Div–curl $\|(I-\Pi)(u\cdot\nabla u)\|_1\le C\|u\|_2\|\nabla u\|_2$ hierarhijski koristi Hardyjev prostor, ne jaku L¹ omeđenost Rieszovih operatora. Iz energetske jednakosti $\int_{b_J}^{t_{2J}}\|g\|_1^2\le C(E(b_J)^2-E(t_{2J})^2)/\nu\to0$. Stoga iz (50) također nužno $\|\Xi\|_{L^2_tL^\infty_x}/J\to\infty$. Projektiranjem cijelog sastavljenog duala nakon maski, Hardy–BMO daje analognu nužnost za $\|(I-\Pi)\Xi\|_{L^2_t{\rm BMO}}/J$. Sve su to alternativni gornji ciljevi za **istu** silu, ne dodatne rezerve.

**Konačni status:** (40), (42)–(54) potvrđeni uz navedene pretpostavke. U A treba isključiti stalnu obnovu kratke jake deformacije i konstruktivnog poravnanja. U B treba dokazati gornju granicu zajedničkog minimuma (48) ili jedinstvenog tlačnog duala (51), odnosno oboriti stvarnu obnovu (52). Globalna regularnost otvorena; ¾D₃ netaknuto.

## 9. Još uža cijena: ne plaća se cijeli izvor kad toplina spriječi dolazak

**CORE PASS.** Za isti D i stvarni potpuno simetrizirani ciklus definiramo
$$
\omega_{j,D}(s)=\sup_{\sigma\ge3K_j^2}\nu\sigma W_D(\sigma,s)\le
 e^{-3\nu K_j^2(t_j-s)_+}\le1.
$$
Mjerljivost slijedi iz kontinuiteta po $\sigma$ i racionalnog supremuma. U (32) možemo zadržati $\omega$ prije primjene Cauchyja:
$$
p_i^{j,D}=\int_{I_i\cap[a,t_{j+1}]}\omega_{j,D}(s)\|f^\#(s)\|_2^2ds,\qquad
H_i^{j,D}=R_i^{-2}\int_{I_i\cap[a,t_{j+1}]}\omega_{j,D}(s)G_B^{3/2}A_B^{1/2}ds.
$$
Cauchy po s i zatim geometrijskim težinama daje istu (32) s $\widehat p_j^{\rm heat},\widehat H_j^{\rm heat}$ umjesto starih cijena; obje su najviše originalne. Stvarna $\chi_j(D)$ **ostaje ista** (ili stvarna grupirana $\chi^\sigma$ ako se koristi §7). Zato je
$$
W_j^{\rm heat}(D)=\chi_j(D)^2\widehat p_j^{\rm heat}/[\nu^2(1+V_j(D))^2]\le W_j(D)
$$
valjan i potencijalno stroži u (33),(47),(48), bez novog budžeta. Vrijedi uz sve D i povrate.

Kod starih $i\le (2/5)j-L\log_2(2+j)$, $L>1/2$, koristimo cijeli prethodni dovršeni interval $|I_{i+1}|\ge c\nu^3/R_{i+1}^2$ pa je $3\nu K_j^2(t_j-s)\ge c_{\rm data}2^{4j/5-2i}\ge c_{\rm data}(2+j)^{2L}$, i
$$
\widehat p_{j,\rm old}^{\rm heat}\le C e^{-c(2+j)^{2L}}2^{j/5}(2+j)^{-3L}\sum m_i.
$$
To je sumabilno i vrijedi u B s rijetkim skupim iznimkama. I stari primljeni rad je sumabilan po istoj ocjeni s korijenom. (46) prije kvadrata ima još bolju indeksnu granicu za sam rad; ove dvije procjene nisu nove neovisne rezerve. Ostatak stvarnog W je još otvoren. Donja ograda (54) odnosi se na izvornu cijenu W, ne na ovaj novi toplinski suženi W bez dodatnog argumenta o stvarnoj dobi izvora.

U rotacijskoj verziji (7) ostaje i član okretanja vektora: dodavanje $c\cdot\nabla B+G_\Omega B$ izvoru $-\Pi[(v_i^+\cdot\nabla)B]$ daje $-\Pi[((v_i^+-c-\Omega x)\cdot\nabla)B+\Omega B]$. Ne uklanjamo samo rotaciju valnog vektora i ne proglašavamo lokalno kruto gibanje bezopasnim bez cijelog ostatka.
