# DRNAS · Obnova poravnanja tlakom u sva tri člana trijade

**GLOBAL REGULARITY — OPEN.** Nastavak [(19a)](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md) i [zajedničkog bloka po stopi prigušenja](MIDDLE_CORE_SIGMA_PHASE_PRESSURE_COMMON_BLOCK_GATE.md). [Izračuni i neuspjeli testovi](pressure_triad/README.md).

**DOKAZANO.** Ako ista putanja ostvari beskonačno mnogo udvostručenja do konačnog vremena, tada u potpunim trijadama možemo zamijeniti **sva tri** faktora brzine solenoidalnim odzivom na gradijent tlaka iz kasnije povijesti. Ukupna pogreška je konačna čak i ako se modul uzima prije zbrajanja kompleksnih trijada i vremena. U bilo koja dva mjesta može se umjesto toga staviti toplinski odziv na stvarnu solenoidalnu silu. Izvodi su za isti fluid i uključuju prijeđeni put kroz sve zone.

**Što to ograničava.** Jedan fiksni raniji odsječak ne može stalno obnoviti red veličine jednog udvostručenja. Novi izvori moraju ući u svaki od triju faktora, održati zajednički predznak nakon grupiranja i proći kvantitativni test (31)–(33) niže. Ne dobivamo zabranu takve obnove za sve podatke. Na prva tri udvostručenja numeričkog smicanja stari dio nosi gotovo sav rad.

## 1. Ista putanja, ista normalizacija

Na glatkim prefiksima neforsiranog rješenja na $\mathbb R^3$, $\nu>0$, koristimo $L=-\Delta$, $H_s=e^{-\nu sL}$, Lerayevu projekciju $\Pi$ i konvenciju iz (19a)
$$
 E=\tfrac12\|u\|_2^2,\quad Z=\tfrac12\|\nabla u\|_2^2,\quad
 G_f=\|\nabla f\|_2^2,\quad A_f=\|Lf\|_2^2,\quad A=A_u,\quad
 Y=Z'=P(u)-\nu A .
$$
Ograde sa skrivenim konstantama čitamo u fiksnim jedinicama prostora i vremena. Ovisnosti o podacima i viskoznosti nisu uniformne po izboru jedinica. Ovdje je $P(u)=\int\omega\cdot(\omega\cdot\nabla)u$, $\omega=\operatorname{curl}u$. Od regularnog vremena $a$ i $Z(a)>0$ fiksiramo $R_j=2^jZ(a)$, prve dosege $t_j$, $I_j=[t_j,t_{j+1})$, $m_j=\int_{I_j}Z$. Za hipotetski konačni slom $t_j\uparrow T_*$ vrijedi
$$
 \sum_jm_j\le E(a)/(2\nu),\qquad
 \int_{I_j}\frac{A}{R_j^2}\,dt\le C_\nu m_j,\qquad
 \int_{I_j}\frac{Z^3}{R_j^2}\,dt\le4m_j .                         \tag{20}
$$
Srednja ograda slijedi iz $Y+(\nu/2)A\le C_\nu Z^3$ po interpolaciji i Youngu, uz **stvarni** rub $-\int_{I_j}Y=-R_j$. To je procjena norme rješenja, bez dodatne stavke energije u radu. Na nedovršenom intervalu rub je $R_j-Z(t)$, ne smije se ispustiti. Za $R(t)=\max_{[a,t]}Z$ vrijedi $dR=1_{\{Z=R,Y>0\}}Y\,dt$ i $\int_{t_j}^t(Y\,ds-dR)=Z(t)-R(t)$.

Uzimamo $\Theta_j$ iz [§8.3](MIDDLE_CORE_ABSOLUTE_RECORD_SOURCE_AUDIT.md), po želji s [lokalnim Gramom](MIDDLE_CORE_FRONT_LOCAL_HELICAL_GRAM_AND_RELATIVE_ZONE_AUDIT.md). Za mjerljiv $D\subset\Theta_j$ pišemo $y_j(D)=\int_DY/R_j$. Tada $0\le y_j(D)\le1$ i $1-y_j(\Theta_j)\le C m_j$. Dokazi za cijele $I_j$ zadržavaju i negativne doprinose. Rez $P_j=P_{|k|>K_j}$, $K_j=K_0 2^{2j/5}$, zamrznut je na **cijeloj povijesti** analiziranog rekorda, $v_j=P_j u$. Ne deriviramo indikatore ni pokretne rezove.

## 2. Što se može ukloniti iz svake trijade

Neka $U(t,s)$ rješava komponentni pasivni problem s punom stvarnom brzinom $u$. Sa znakovima
$$
 c=(u\cdot\nabla)u,\qquad g=-\nabla p=(I-\Pi)c,\qquad F=-\Pi c,
 \qquad (\partial_t+\nu L)u=F
$$
za bilo koji regularni početak $r\le t_j$ imamo dvije točne reprezentacije
$$
 z_r=U(t,r)u(r),\qquad w_r=\int_r^t U(t,s)g(s)\,ds,\qquad u=z_r+w_r,
$$
$$
 b_{jr}=P_j\Pi w_r=P_j\int_r^t\Pi(U(t,s)-H_{t-s})g(s)\,ds,\qquad
 d_{jr}=P_j\int_r^t H_{t-s}F(s)\,ds .                              \tag{21}
$$
Dakle $v_j=b_{jr}+P_j\Pi z_r=d_{jr}+P_j H_{t-r}u(r)$. Ni $z_r$ ni $w_r$ ne moraju biti solenoidalni. Trenutna projekcija gradijenta je nula. Odziv postoji zbog transporta prije projekcije. Bez obzira na promjenu oblika donora, transport se uvijek računa s $u$, uključujući reakciju na ranije tlakove. Ovo razlaganje ne izolira uzročni učinak uklanjanja dijela početnih podataka iz NS.

### 2.1. Stara brzina može stvarati fine skale, ali ima konačnu integralnu cijenu

Stavimo $o=\Pi z_r$ ili $o=H_{t-r}u(r)$. Na svakom prefiksu do $T<T_*$ vrijedi
$$
 \sup_{r\le t\le T}G_o(t)+\nu\int_r^T A_o\,dt
 \le C\left[Z(r)+\frac{\|u(r)\|_\infty^2}{\nu}\int_r^T Z\,dt\right]=:W(r,T).
                                                                    \tag{22}
$$
Za toplinu dovoljan je prvi član. Za pasivni dio stavimo $z=z_r$. Test jednadžbe s $Lz$ daje
$$
 \tfrac12G_z'+\nu A_z
 =-\int\partial_k z_l\,\partial_k u_i\,\partial_i z_l
 \le C\sqrt Z\|\nabla z\|_4^2
 \le C\sqrt Z\|u(r)\|_\infty\sqrt{A_z}.
$$
Nestaje samo prijenos ukupne derivacije. Posljednja procjena slijedi integriranjem jednog izvoda u $\int|\nabla z|^4$, Cauchyjem, $\|\nabla^2 z\|_2^2=A_z$ i principom maksimuma. Young i kontrakcija projekcije daju (22). Također $\int_r^T G_o\le E(r)/\nu$. Za fiksni $r$ konstante su jednolike prema $T_*$. Pomoćna pasivna jednadžba ne dodaje raspoloživu disipaciju NS.

### 2.2. Puni kompleksni ciklus prije uzimanja modula

Pišimo $\mathfrak T(f_1,f_2,f_3)$ za simetričnu polarizaciju [potpunog ciklusa](MIDDLE_CORE_RESONANCE_TRIAD_PHASE_AND_REGENERATION.md) $T(f)$. Na $p+q+k=0$ prvo se trima valovima dodijele tri Fourierova vektora, potom se prosječi šest permutacija parova val–vektor u
$$
 (2\pi)^{-3/2}|k|^2\,\widehat f_k\cdot
  [\widehat f_p\times(iq\times\widehat f_q)] .
$$
Još se prosječi po dodjelama polja valovima. Tako je $\mathfrak T(f,f,f)=T(f)$, $\operatorname{Re}\iint T(f)\,dp\,dq=P(f)$. Za svaku fiksnu dodjelu simetrizirani izraz omeđen je s
$$
 C |p||q||k|\,|\widehat f_p||\widehat f_q||\widehat f_k| .            \tag{23}
$$
Naime gradijentni dio rotacijskog oblika nestaje zbrajanjem $p,q$ jer je $\widehat f_k\perp k$. Za fiksnog advektora $p$ zamjena $q,k$ daje razliku $|k|^2-|q|^2$ uz kontrakciju s $iq$. Njihove su ograde $|p|(|k|+|q|)$ i $\min(|q|,|k|)|\widehat f_p|$. Umnožak daje (23), uključujući nulte modove. Pojedinačni usmjereni prijenos ne mora imati ovu ogradu.

Neka $\|\cdot\|_\triangle$ znači $L^1(dp\,dq)$ na potpunim trijadama. Za bilo koji izbor prvog faktora vrijedi
$$
 \|\mathfrak T(f,h,l)\|_\triangle
 \le C A_f^{1/2}G_h^{3/8}A_h^{1/8}G_l^{3/8}A_l^{1/8}.                \tag{24}
$$
U (23) uzmemo inverzne Fourierove transformacije od $|\xi||\widehat f(\xi)|$ i analogno za druga dva faktora. Integral konvolucije ima Hölderove eksponente $6,12/5,12/5$. Soboljev i interpolacija s $L^2$ daju (24). Dovoljno je prvo raditi s ograničenim spektrom i prijeći na limes. Oštri rez koristimo samo na $L^2$ normama. Za niske valove (23) i Cauchy daju
$$
 \|T(u)-T(v_j)\|_\triangle\le C K_j^{5/2}\sqrt{E(a)}\,Z,\qquad
 0\le A-A_{v_j}\le 2K_j^2 Z.
$$
Budući da je $K_j^{5/2}=O(R_j)$, obje razlike su sumabilne nakon integracije i dijeljenja s $R_j$.

## 3. Zamjena u sva tri mjesta, uključujući kasniji početak

**Teorem.** Za fiksni $r$ i na svim sljedećim dovršenim intervalima neka svaki $f_{j,l}$ neovisno bude $v_j,b_{jr}$ ili $d_{jr}$, a $h_j$ bilo koji od njih. Vrijedi
$$
 \boxed{\quad \sum_{j:t_j\ge r}\epsilon_j<\infty,\qquad
 \epsilon_j=\frac1{R_j}\int_{I_j}
 \left(\|T(u)-\mathfrak T(f_{j,1},f_{j,2},f_{j,3})\|_\triangle
       +\nu|A-A_{h_j}|\right)dt .\quad}                          \tag{25}
$$
Može se uzeti maksimum po svim izborima unutar integrala. I pojedinačni članovi ekspanzije s barem jednim starim faktorom zadovoljavaju istu apsolutnu sumabilnost rada. Ne tvrdimo to za neusrednjene permutacije ili za zbroj modula proizvoljno usitnjenih izvora prije ponovnog sastavljanja faktora.

**Dokaz.** Za skup uzastopnih dovršenih intervala $n\le j<N$ počevši nakon $r$, stavimo $R_\flat(t)=R_j$ na $I_j$, $B=\sum_{n\le j<N}m_j$, $W=W(r,t_N)$ i $G_o,A_o$ sada za zbrojeve normnih kvadrata oba stara dijela. Sve konstante dalje mogu ovisiti o $\nu,a$ i podacima, ne o kraju prefiksa. Po (20),(22)
$$
 \int A_o\le C W,\quad
 \int\frac{A+A_o}{R_\flat^2}\le C(B+W/R_n^2),\quad
 \int\frac{(Z+G_o)^3}{R_\flat^2}\le C(B+W^2/R_n^2).
$$
Posljednje koristi $\int G_o\le 2E(a)/\nu$. Oduzmimo trilinearne izraze teleskopski. Postavimo stari faktor na prvo mjesto u (24). Hölder u vremenu s eksponentima $2,4,4$ daje za visoku razliku
$$
 C\int\sqrt{A_o}\left(\frac{(Z+G_o)^3}{R_\flat^2}\right)^{1/4}
                \left(\frac{A+A_o}{R_\flat^2}\right)^{1/4}
 \le C\sqrt W(B+W^2/R_n^2)^{1/4}(B+W/R_n^2)^{1/4}.             \tag{26}
$$
Viskozna razlika visokih polja omeđena je s $C\sqrt W(B+W/R_n^2)^{1/2}$ po razlici kvadrata. Niske razlike koštaju $CB$. Za fiksni početak sve su ograde konačne i uniformne po $N$. Dokaz nije koristio buduću ogradu na $Z$.

**Pomični početak.** Za hipotetski beskonačan niz postoji neopadajući niz $r_j=t_{i(j)}\uparrow T_*$, $i(j)<j$ za kasne $j$, za koji (25) i dalje vrijedi. Uzmimo za svaki $i$ konačnu ogradu $W_i$ iz (22) za $r=t_i$ uz $\int_{t_i}^T Z\le E(a)/(2\nu)$. Biramo strogo rastuće $n_i>i$ tako da desna strana (26), viskozna i niska pogreška zajedno budu manje od $2^{-i}$ s $n=n_i$, $W=W_i$, $B=\sum_{j\ge n_i}m_j$. To je moguće jer $B\to0$, $R_n\to\infty$ za svaki fiksni $i$. Na $n_i\le j<n_{i+1}$ postavimo $r_j=t_i$. To je egzistencijalna selekcija za dokaz. Nema univerzalnog roka zaborava u tom koraku.

### 3.1. Kvantitativna podklasa s ograničenim $R_jm_j$

Na samoj fronti $Z\ge R_j$. Oznaka $\epsilon_j(\Theta_j)$ sužava vremenski integral u (25) na $\Theta_j$. Ako $W\le C R_j$, na jednom intervalu (26) tamo se poboljšava na
$$
 \epsilon_j(\Theta_j)\le C\,[m_j+\sqrt{Wm_j}+W/R_j] .              \tag{27}
$$
Doista $(Z+G_o)^3/R_j^2\le C Z$ na fronti, a $x^{1/4}(x+y)^{1/4}\le(x+y)^{1/2}$. Općenito (27) vrijedi za bilo koji izbor $i(j)$ s $W(t_{i(j)},t_{j+1})\le C R_j$.

Ako $\sup_j R_jm_j/\nu^3<\infty$, tada $\sum_{k\ge i}m_k\le C/R_i$ i $\|u(t_i)\|_\infty\le C_{\rm data}R_i$ po [ogradi vršne brzine prije (12)](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md). Slijedi $W(t_i,t_{j+1})\le C R_i$. S početkom $i=j-L$ pogreška na fronti je najviše $C(m_j+2^{-L/2})$. Fiksni veliki $L$ prisiljava gotovo sav rad na obnovu u posljednjih $L+1$ intervala. S $L=\lceil(2+\delta)\log_2(1+j)\rceil$, $\delta>0$, pogreška je sumabilna. Rani početak skratimo do $a$. Ovo ne pretpostavljamo za opću putanju.

## 4. Isti tlak u povijesti faze

Neka $r=r_j$ zadovoljava (25), ili njegovu verziju na fronti. Uzmimo $f_l$ iz $\{b_{jr},d_{jr}\}$ pa sva tri počinju nulom. Stvarni izvori za njih su
$$
 S_b=-P_j\Pi[(u\cdot\nabla)w_r],\qquad S_d=P_jF,\qquad
 (\partial_t+\nu L) f_l=S_{f_l}.
$$
Ovdje je $S_b$ dobiven iz pasivne jednadžbe za $w_r$ jer $\Pi g=0$. Nije dopušteno zamijeniti $w_r$ sa $\Pi w_r$ u advekciji. Na razini trijade $\mathcal T=\mathfrak T(f_1,f_2,f_3)$, $\sigma=|p|^2+|q|^2+|k|^2$,
$$
 \mathcal T'+\nu\sigma\mathcal T=\mathcal J
 =\sum_{l=1}^3\mathfrak T(f_1,\ldots,S_{f_l},\ldots,f_3).
                                                                    \tag{28}
$$
Točno je i $\operatorname{Im}(\overline{\mathcal T}\mathcal T')=\operatorname{Im}(\overline{\mathcal T}\mathcal J)$, bez dijeljenja na nulama. Sve interakcije preko reza i tlak postoje u $u,w_r,F$. Toplina nema izravnu kutnu brzinu. Jednakost ne daje predznak faznog pomaka.

Za mjerljiv $D\subset\Theta_j$ definiramo potpisanu mjeru po stopi prigušenja
$$
 X_j(D)=\sigma_\#\operatorname{Re}\int_r^{t_{j+1}}
    W_D(\sigma,s)\mathcal J(s)\,ds,\qquad
 W_D(\sigma,s)=\int_{D\cap[s,t_{j+1}]}e^{-\nu\sigma(t-s)}dt .
$$
Oznaka $\sigma_\#$ znači potisak mjere s gustoćom u $dp\,dq$. Na $\mathbb R^3$ koristi se faktor $1/|\nabla\sigma|$ pri integraciji po plohi. Po Duhamelu $X_j(D)=\sigma_\#\operatorname{Re}\int_D\mathcal T(t)dt$. Početni rub je točno nula za ove faktore. Za puni $v_j$ dolazi $W_D(\sigma,r)T(v_j(r))$ uz njegov stvarni izvor. Na ranijem kraju mjerenja gornju granicu u oba integrala zamijenimo tim krajem. Indikator $D$ se ne derivira. Negativni, izvanfrontalni i povratni impulsi prije $D$ ostaju u $\mathcal J$.

Stavimo
$$
 \mathcal A_j(D)=\int_D\|\mathcal T\|_\triangle,\qquad
 \lambda_j(D)=\frac{X_j(D)^+(\mathbb R_+)}{\mathcal A_j(D)},\qquad
 \mathcal C_j(D)=\frac{X_j(D)^+(\mathbb R_+)-\nu\int_D A_{h_j}}{R_j} .
                                                                    \tag{29}
$$
To je pozitivna varijacija **nakon** zajedničkog integrala. Omjer je nula za nulti nazivnik, inače u $[0,1]$. Može se zadržati točan negativni dio kao oštriji potpisani test. Modul, pozitivna varijacija i ukupna masa prije normalizacije razlikuju se od onih za $T(u)$ najviše za $R_j\epsilon_j$ po (25). Za same omjere to nije dokazano.

Slijedi $y_j(D)\le \mathcal C_j(D)+\epsilon_j$. Definirajmo $\mathcal K_j(D)$ kao minimum od $\mathcal C_j(D)$ za sve navedene izbore, stare $C_j^{\rm phase}(D)$ iz (19a) i njezine verzije s grupiranjem po $\sigma$ za $v_j$. Tada
$$
 \boxed{\quad\sum_j\left(1-\inf_{D\subset\Theta_j}
 [\mathcal K_j(D)+B_j^p(\Theta_j\setminus D)]\right)_+<\infty .\quad} \tag{30}
$$
Zaista na komplementu vrijedi uniformna (17) iz istog rada. Ako je $B_j^p\ge1$ dovoljna je ograda $y\le1$, inače pri razlici kvadrata zbroj korijena ne prelazi dva. Zbroj svih pogrešaka je konačan neovisno o $D$. Dodavanje oštrijih gornjih ograda u minimum ne znači da je divergencija pojačanog deficita dokaz divergencije izvornog (19a). Bilo koja stvarno dokazana kontradikcija isključila bi tu putanju.

Isti dokaz daje za bilo koju konačnu ili prebrojivu mjerljivu particiju primateljskih vremena apsolutnu sumu pogrešaka iz (25) najviše $\epsilon_j$ ako se po dijelovima biraju različite trojke. Za miješanje s (19a) njegov tlačni dio računa se na uniji svih njemu dodijeljenih vremena. Jednom se oduzima viskoznost na svakom primatelju. Po zonama se ne dijeli cijeli budžet svakom paru. Proizvoljno rezanje samih Fourierovih faktora prostornim maskama zahtijevalo bi dodatne komutatore.

## 5. Koji dio izvora stvarno može obnavljati fazu

Sljedeći rezultat radi s **izvorom** u (28), prije njegove integracije. Fiksiramo $r=a$ i skraćujemo $z=z_a$, $w=w_a$, $B=\Pi w$, $l=(I-\Pi)w$. Ovdje $B$ označava polje, ne raniji broj iz (26). Budući da je $u$ solenoidalan, točno je $l=-(I-\Pi)z$. Testiramo tri faktora $b_{ja}=P_j B$.

### 5.1. Dva dijela neposrednog izvora imaju konačnu cijenu

Prije reza vrijedi
$$
 (\partial_t+\nu L)B=S_*+e,\quad
 S_*=-\Pi[(w\cdot\nabla)B],\quad
 e=-\Pi[(z\cdot\nabla)B]+\Pi[(\nabla u)^T l],\qquad
 \int_a^{T_*}\|e\|_2^2\,ds<\infty .                              \tag{31}
$$
Naime $l$ je gradijent pa $-(u\cdot\nabla)l=-\nabla(u\cdot l)+(\nabla u)^T l$. Prvi član u $e$ košta najviše $\|u(a)\|_\infty^2\int G_B<\infty$ jer je $B=u-\Pi z$. Za drugi je bitna projekcija **poslije** množenja. Za proizvoljan solenoidalan $\phi\in L^2$ koristimo div–curl teorem Coifmana, Lionsa, Meyera i Semmesa i dualnost Hardyjeva prostora i BMO, kao u [izvodu za tlak](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md)
$$
 \left|\int l_i\,(\phi\cdot\nabla)u_i\right|
 \le C\|l\|_{\rm BMO}\,\|\phi\|_2\sqrt{2Z}
 \le C\|u(a)\|_\infty\,\|\phi\|_2\sqrt{2Z}.
$$
Ovdje je $\operatorname{div}\phi=0$, a $\nabla u_i$ je bez vrtloženja. Koristi se $\|(I-\Pi)z\|_{\rm BMO}\le C\|z\|_\infty$, bez pretpostavke $L^\infty$ kontrakcije Leraya. Referenca je Coifman, Lions, Meyer i Semmes, *Compensated compactness and Hardy spaces*, J. Math. Pures Appl. 72 (1993), 247–286. Tako $\int\|e\|_2^2\le C\|u(a)\|_\infty^2 E(a)/\nu$. Za bilo koji fiksni kasniji $r$ vrijedi analogno s njegovim podacima.

U $S_*$ svi faktori potječu iz (21). No $w$ još sadrži nesolenoidalni dio. Ne pretpostavljamo da je $S_*$ autonomna NS sila. Ako se zadrži $-\Pi[(u\cdot\nabla)B]$ umjesto $S_*$, u ostatku je dovoljan samo drugi član $e$. Oba oblika imaju isti vodeći izvor u smislu iduće ograde. Konačna cijena trenutnog ulaza ne daje ogradu na njegovo kasnije pojačanje u $B$.

### 5.2. Zbroj svih povrataka jednog izvora

Za stvarni izvor $f(s)$ neka $\mathcal J_{j,f}$ bude zbroj triju zamjena iz (28) s $P_j f$ i druga dva faktora $P_jB$. Za svako $s\le t_{j+1}$ vrijedi
$$
 \iint W_D(\sigma,s)|\mathcal J_{j,f}|\,dp\,dq
 \le \frac C\nu \|f(s)\|_2\,G_B(s)^{3/4} A_B(s)^{1/4}.
$$
Za svaki član rotacijskog oblika $W_D\le 1/(\nu\sigma)$ poništava najviše dva izvoda. Izvod koji ostaje uvijek se može staviti na jedan od dva faktora $B$ jer je treći val negativan zbroj prva dva. Zatim Fourierov Young daje $\|f\|_2\sqrt{G_B}\|\widehat B\|_1$ i rascjep po polumjeru daje $\|\widehat B\|_1\le C G_B^{1/4}A_B^{1/4}$. Ako je $s\in I_i$, $i<j$, možemo još zadržati faktor $\exp(-3\nu K_j^2(t_j-s))$. Za samu sumabilnost nije potreban.

Stavimo
$$
 H_i=\frac1{R_i^2}\int_{I_i}G_B^{3/2} A_B^{1/2}\,ds,\qquad
 p_i(f)=\int_{I_i}\|f\|_2^2\,ds,\qquad
 \mathcal L_j(f,D)=\frac1{R_j}\int_a^{t_{j+1}}\!\!\iint
                    W_D|\mathcal J_{j,f}|\,dp\,dq\,ds .
$$
Ovdje $H_i$ označava pomoćni integral po intervalu, dok je $H_{t-s}$ u (21) toplinski operator. Cauchy, (20) i (22) daju $\sum H_i<\infty$ jer su $\int G_B^3/R_\flat^2$ i $\int A_B/R_\flat^2$ konačni. Dakle
$$
 \mathcal L_j(f,D)\le \frac C\nu\sum_{i\le j}2^{i-j}\sqrt{p_i(f)H_i},\qquad
 \sum_j\sup_D\mathcal L_j(e,D)
 \le\frac{2C}\nu \sqrt{\sum_i p_i(e)}\,\sqrt{\sum_i H_i}<\infty.     \tag{32}
$$
Ista ocjena pokriva **svaki** dio stvarnog izvora u $L^2_tL^2_x$. Faktor dva je točno $\sum_{j\ge i}2^{i-j}$. Nema množenja cijene brojem dolazaka u različite zone. Ograda za $e$ vrijedi čak i uz apsolutnu vrijednost prije integracije po dobi, frekvenciji i vremenu. To je dodatna informacija u odnosu na (25).

### 5.3. Potpisani ostatak i neovisni dovoljan test

Za $f=S_*$ izračunajmo $X_{*,j}(D)$ po (28)–(29) sa samo $\mathcal J_{j,S_*}$, **zadržavajući stvarne faktore** $P_j B$. Označimo
$$
 \chi_j(D)=\frac{X_{*,j}(D)^+(\mathbb R_+)}{R_j\mathcal L_j(S_*,D)},\qquad
 V_j(D)=\frac{\nu}{R_j}\int_D A_{P_jB}\,dt,\qquad
 \widehat p_j=\sum_{i\le j}2^{i-j}p_i(S_*),\quad
 \widehat H_j=\sum_{i\le j}2^{i-j}H_i.
$$
Omjer je nula pri nultom nazivniku, inače $0\le\chi_j\le1$. Za razliku od $\lambda_j$ sada mjerimo poništenje i među **izvornim** vremenima, prije toplinskog odziva. Nema pretpostavke o njihovoj međusobnoj neovisnosti. Iz (25),(28),(31),(32), za svaki $D\subset\Theta_j$ simultano,
$$
 y_j(D)+V_j(D)\le \chi_j(D)\mathcal L_j(S_*,D)+\delta_j
 \le \frac C\nu\chi_j(D)\sqrt{\widehat p_j\widehat H_j}+\delta_j,\qquad
 \sum_j\delta_j<\infty .
$$
Možemo uzeti $\delta_j=\epsilon_j+\sup_D\mathcal L_j(e,D)$. U (30) stoga se može dodati i $\chi_j(D)\mathcal L_j(S_*,D)-V_j(D)$ u minimum. Za $D=\Theta_j$ na cijelom kasnom repu $1-y_j(D)+\delta_j\le1/2$ i $\sum_j\widehat H_j=2\sum_iH_i$. Slijedi nužnost
$$
 \boxed{\quad
 \sum_{j\ {\rm kasni}}
 \frac{\nu^2(1+V_j(\Theta_j))^2}{\chi_j(\Theta_j)^2\,\widehat p_j}
 <\infty .\quad}                                                   \tag{33}
$$
Ako je nazivnik nula na proizvoljno kasnim indeksima, prethodni red već daje kontradikciju. Cijeli dokaz vrijedi i na $D_j\subset\Theta_j$ s $\liminf y_j(D_j)>0$, uz konstantu ovisnu o toj granici. Tako se može raditi na istim vremenima kao u [zajedničkom bloku, §3](MIDDLE_CORE_SIGMA_PHASE_PRESSURE_COMMON_BLOCK_GATE.md) na indeksima s dovoljnim radom, bez proglašavanja da je svaki indeks tog bloka dobar.

**DOKAZANA DOVOLJNA PODKLASA.** Iz (33) slijedi nastavak ako je $\chi_j^2\widehat p_j/(1+V_j)^2\le C(1+j)\log(2+j)$ na skupu indeksa divergentne $\sum[(1+j)\log(2+j)]^{-1}$ mjere. Isti zaključak daje odgovarajuća ograda samo na $\widehat p_j$ bez ikakvog zahtjeva na faze. Na disjunktnim blokovima $J\le j<2J$, $J=2^n$, nužno je
$$
 \frac1{J^2}\sum_{J\le j<2J}
 \frac{\chi_j^2\widehat p_j}{(1+V_j)^2}\longrightarrow\infty
$$
po Cauchyju. Ove dovoljne provjere koriste normu izvora i koherenciju, bez faktora $Y$ u integrandu. Moguće je uzeti i cijelu rastuću frontu umjesto $\Theta_j$ jer je njezin $y_j=1$. Za $D=I_j$ dokaz (25) na cijeloj povijesti također daje (33) s $y_j(I_j)=1$, uključujući sve padove i bez odabira fronte.

**Uklanjanje krutog prijenosa.** Originalni $S_*$ može se zamijeniti sa $S_*+\Pi[(c_0(s)\cdot\nabla)B]$ za proizvoljan prostorno konstantan vektor $c_0(s)$. Zbroj triju zamjena u $\mathcal J$ dobiva faktor $i c_0\cdot(p+q+k)=0$. Dakle $\chi_j$ i $\mathcal L_j$ ne mijenjaju se. U $p_i$ možemo rabiti kvadrat udaljenosti $S_*$ od $\operatorname{span}\{\partial_1B,\partial_2B,\partial_3B\}$ u svakom vremenu. To je obična ortogonalna projekcija, uključujući degeneracije. Mjerljivost udaljenosti slijedi iz infimuma po racionalnim trojkama. Ta redukcija ne vrijedi pojedinačno za prostorno različite brzine zona.

## 6. Daljnji napad na (33). Dob, jačina i položaj izvora

Možemo zahtijevati da u (33) ostane samo prijenos u kojem **advektivni faktor** nastaje iz dovoljno svježeg i jakog tlaka baš ondje gdje djeluje na gradijent $B$. Dokaz je na istoj putanji. Za opći niz cijena se određuje prema $m_i$ **izvornog** intervala, a ne prema $m_j$ svakog budućeg primatelja.

Na hipotetskom singularnom repu vrijedi
$$
 m_i\ge c\nu^3/R_i,\qquad
 \int_{I_i}G_B\le C m_i,\qquad H_i\le C m_i .                         \tag{34}
$$
Prvo integriramo $(-1/Z)'\le C Z/\nu^3$ od $t_i$ do $t_{i+1}$. Od proizvoljnog $s\in I_i$ do $t_{i+1}$ isto daje
$1/Z(s)\le1/(2R_i)+C m_i/\nu^3$. Dakle $Z$ jednoliko raste iznad svakog fiksnog praga na repu, bez monotonosti unutar intervala. Po (22) je $G_B\le C Z$ na repu i $\int_{I_i} A_B/R_i^2\le C(m_i+R_i^{-2})\le C m_i$. Cauchy daje zadnju tvrdnju. Rani konačni intervali ne utječu na zaključke.

### 6.1. Rez unutar transportiranog gradijenta

Neka je $0<\alpha_i\le1$ i $V_i^*=\alpha_i\nu^2/m_i$ u ovom odjeljku. Ta brzina ne označava raniji prag iz (14). Koristimo [ogradu (10) iz zajedničkog bloka](MIDDLE_CORE_SIGMA_PHASE_PRESSURE_COMMON_BLOCK_GATE.md) na cijeloj povijesti do kraja $I_i$,
$\|g\|_\infty\le C_0 R_i^3/\nu^4$ za dovoljno kasne $i$. To je lokalna procjena zaglađivanjem pod dostignutom ogradom $Z\le2R_i$ na prethodnom prozoru trajanja reda $\nu^3/R_i^2$. Nije procjena iz pozitivnosti $Y$ izvan fronte.

Odaberimo
$$
 q_i^*=\frac{\nu^4 V_i^*}{C_0 R_i^3},\qquad
 d_i^*=\nu^{-1}\left(\frac{C_1\sqrt{E(a)}}{V_i^*}\right)^{4/3},
 \qquad L_i^*=1+\log(d_i^*/q_i^*).
$$
Za kasne indekse $d_i^*/q_i^*\to\infty$ jer je $V_i^*\le C R_i/\nu$. Za $s\in I_i$ definiramo
$$
 w_i^+(s)=\int_{\substack{\tau\in[q_i^*,d_i^*]\\s-\tau\ge a}}
 U(s,s-\tau)\!
 \left[1_{\{|g(s-\tau)|>V_i^*/(L_i^*\tau)\}}\,g(s-\tau)\right]d\tau,
 \qquad
 v_i^+(s,x)=1_{\{|w_i^+(s,x)|>V_i^*\}}w_i^+(s,x).
$$
Znak $+$ označava prekoračenje norme. U vektorima ostaju svi predznaci. Vrijedi
$$
 \|w(s)-v_i^+(s)\|_\infty\le4V_i^*.                                \tag{35}
$$
Doista dio stariji od $d_i^*$ je $U(s,s-d_i^*)w(s-d_i^*)$ kad postoji, inače nula. Njegova norma je najviše $V_i^*$ po Nashovoj ogradi $2\to\infty$ za pasivni drift, $\|w(t)\|_2\le2\sqrt{2E(a)}$ i dovoljnom $C_1$. Najkraće dobi koštaju najviše $q_i^* C_0 R_i^3/\nu^4$. U srednjem rasponu odbačeni dio daje najviše $V_i^*\int_{q_i^*}^{d_i^*}d\tau/(L_i^*\tau)$ po principu maksimuma. Posljednji prostorni rez dodaje najviše $V_i^*$. Prostorno odrezani $g$ **nije** tretiran kao gradijent. Nema zamjene $\Pi U$ s $U\Pi$.

Uvedimo stvarni dio izvora
$$
 f^+(s)=-\Pi[(v_i^+(s)\cdot\nabla)B(s)]\quad(s\in I_i).
$$
Procjena (32) sada daje uniformno po svim skupovima primatelja
$$
 \mathcal L_j(S_*-f^+,D)
 \le C\sum_{i\le j}2^{i-j}\alpha_i .                               \tag{36}
$$
Naime $p_i(S_*-f^+)\le16(V_i^*)^2\int_{I_i}G_B$, zatim (34). Za rane $i$ stavimo $f^+=S_*$. Sve konstante u (36) neovisne su o $\alpha_i$. Ovaj rezultat uključuje uzastopnu primopredaju kroz proizvoljno mnogo zona. Ne zbrajamo normu svakog puta tlaka odvojeno.

* Ako je $\sum_i\alpha_i<\infty$, (36) je apsolutno sumabilna. Tada se i u (30) umjesto izvora iz §5.3 može koristiti $f^+$ s vlastitim koeficijentom $\chi_j^+$ i vlastitom $\mathcal L_j$, bez promjene zaključka. Za spori pad $m_i$ prag pritom ne mora rasti.
* Ako je $\alpha_i=\alpha>0$ dovoljno malen i **fiksan**, desna strana je najviše $1/4$. Sada $V_i^*\to\infty$ i $d_i^*\to0$. U dokazu (33) ostaje, za dovoljno kasne $j$, barem $(1+V_j)/2$ jer $1-y_j+\delta_j\to0$. Zato (33) vrijedi za $\chi_j^+$ i $\widehat p_j(f^+)$ čak i s ovim strožim rezom. Ovdje pogreška od $1/4$ po rekordu **nije** sumabilna i ne prenosi koeficijent jedan iz (30).

Tako se test (33) može primijeniti i na gornju ogradu
$$
 p_i(f^+)\le \int_{I_i}\int_{\{|w_i^+|>V_i^*\}}
                  |w_i^+\cdot\nabla B|^2\,dx\,ds .                 \tag{37}
$$
Ovo je preklapanje nakon stvarnog transporta, s pravim smjerom advekcije. Ne zahtijeva prostornu lokalizaciju kiralnih Fourierovih projekcija. Zajednički pomak može se ukloniti prije računanja cijene kao u §5.3. Za fazni test mora se izračunati $\chi_j^+$ iz punih zamjena za $f^+$, bez zamjene modula zbrojem zasebnih modula zona.

### 6.2. Ograničeni $R_i m_i/\nu^3$. Istodobno ograničenje odgode i koherencije

U ovoj podklasi možemo ukloniti i prevelike dobi na skali **samog** rekorda. Iz (34) je $c R_i\le Z\le2R_i$ na $I_i$, pa $|I_i|\asymp\nu^3/R_i^2$. Po ogradi vršne brzine $\|w(t_k)\|_\infty\le C R_k/\nu$. U (35) zamijenimo početak starog dijela vremenom $t_{i-L}$ s fiksnim dovoljno velikim $L$. Njegov ostatak po principu maksimuma je najviše $C2^{-L}R_i/\nu\le V_i^*$. U definiciji novih dobi možemo uzeti fiksnu gornju ogradu $d_i^*=C_L\nu^3/R_i^2$ na $s-t_{i-L}$ i eksplicitno rezati na $t_{i-L}$. Donja je $q_i^*\asymp\nu^3/R_i^2$, uz izbor malenog $\alpha$ i dovoljno velikog $C_L$. Omjer dobi je ograničen. Dakle potrebni su impulsi s
$$
 t_{\rm adv}-t_{\rm tlak}\asymp\nu^3/R_i^2,\qquad
 |g(t_{\rm tlak},x)|\ge c R_i^3/\nu^4,\qquad
 |w_i^+(t_{\rm adv},z)|\ge c R_i/\nu .                              \tag{38}
$$
Mjesta $x,z$ su povezana propagatorom i ne moraju se poklapati.

Iz (35) je $\|v_i^+\|_\infty\le C R_i/\nu$, pa $p_i(f^+)\le C R_i^2m_i/\nu^2$ i $\sqrt{p_i(f^+)H_i}\le C$ s fiksnom $\nu$. Po (32) odbacivanje svih vremena izvora $i<j-L'$ košta najviše $C2^{-L'}$ na svakom primatelju. Izaberimo $L'$ fiksan s cijenom manjom od $1/8$. U preostalom dijelu je $\mathcal L_j$ jednoliko omeđen odozgo, a pozitivna primljena masa podijeljena s $R_j$ omeđena odozdo pozitivnom konstantom po (25),(32),(36). Stoga **svaki dovoljno kasni rekord** zahtijeva $\chi_j^{+,{\rm recent}}\ge c>0$ iz tako ograničenog prozora. To vrijedi i za $D=I_j$. Nemogućnost ijednog od tih uvjeta na proizvoljno kasnim indeksima isključuje slom u toj podklasi. Nismo dokazali da je bilo koji nemoguć za sve njezine članove.

### 6.3. Niz s proizvoljnim skupim iznimkama

Postavimo $X_i=R_i m_i/\nu^3$, $\overline X_j=\sum_{i\le j}2^{i-j}X_i$. Iz (32), (34), (35) i ograde brzine slijedi na općem repu
$$
 1+V_j\le C\chi_j^+\overline X_j
$$
za fiksan malen prag i dovoljno kasne $j$. Naime $\sqrt{p_i(f^+)H_i}\le C R_i m_i$ uz fiksni $\nu$, a pogreška u donjoj ogradi rada je najviše $1/2$. Izostane li taj rast, slijedi kontradikcija. Posebno je za bilo koji neograničen podniz s $\sup\overline X_j<\infty$ na njemu nužno $\liminf\chi_j^+>0$. Ovdje nije potrebno da svi raniji intervali imaju jednoliko ograničen $X_i$. Samo malen $X_j$ bez kontrole starijih članova nije dovoljan za taj zaključak.

## 7. Može li već prvi fazni odgovor prisilno biti nepovoljan?

**KONTRATEST.** Ne može. Prethodni test kratke dobi promatrao je kontrakciju tlaka s jednim terminalnim smjerom. Ovdje ispitujemo i sva tri faktora $B$ te njihov **kvadratni izvor** iz (31). Na kratkom vremenu od $a=0$ za glatki podatak $U_0$ vrijedi u dovoljno visokoj Soboljevljevoj normi
$$
 g_0=(I-\Pi)(U_0\cdot\nabla)U_0,\quad
 w=t g_0+O(t^2),\quad B=t^2 B_2+O(t^3),\quad
 B_2=-\tfrac12\Pi[(U_0\cdot\nabla)g_0],
$$
$$
 S_*=t^3 S_3+O(t^4),\qquad S_3=-\Pi[(g_0\cdot\nabla)B_2].
$$
Slijedi diferenciranjem (21). U $B_2$ projekcija uklanja i $g'_0$ i $\Delta g_0$. Viskoznost i promjena tlaka ostaju u višim redovima. Bez reza ili s rezom ispod prvih nenultih modova,
$$
 P(B)=t^6 P(B_2)+O(t^7),\quad
 \operatorname{Re}\iint\mathcal J_{S_*}(t)=t^7 DP(B_2)[S_3]+O(t^8).
$$
Stoga je potpisana masa iz Duhamelova člana $S_*$ na $[0,h]$ jednaka $h^9 DP(B_2)[S_3]/72+O(h^{10})$. Faktor $1/72$ dolazi iz $\int_0^h (h-s)s^7 ds$. To nije sav rani rad, što se vidi i iz različitih redova u $h$.

Na torusu s prostornim srednjakom uzmimo šest valova $(1,0,0),(0,1,0),(1,1,0),(1,0,1),(0,1,-1),(0,0,1)$. Na svakom od njih je $\widehat U_0(k)=k\times h_k/2$, a na suprotnom konjugat. Dva popisa Gaussovih cijelih brojeva $h_k$, [potpuna racionalna konvolucija](pressure_triad/exact.py) i [egzaktni razlomci](pressure_triad/exact.json) daju

| podatak | $P(U_0)$ | $P(B_2)$ približno | $DP(B_2)[S_3]$ približno | $DP(U_0)[B_2]$ |
|---|---:|---:|---:|---:|
| 1 | $3/4$ | 16.03058 | 288.25266 | $-14083/3600$ |
| 2 | $9/4$ | 10.96640 | 30.68964 | $17029/1200$ |

Ovo su Taylorovi koeficijenti pune jednadžbe bez Galerkinova odrezivanja generiranih modova. Za prijenos predznaka na $\mathbb R^3$ neka je $\varphi$ realna, parna, glatka, kompaktno podržana, nenegativna i pozitivna kraj nule. Umjesto pojedinačnih koeficijenata uzmimo
$$
 \widehat U_\varepsilon(\xi)=\varepsilon^{-3}
 \sum_k\varphi((\xi-k)/\varepsilon)\Pi(\xi)\widehat U_0(k).
$$
Za svaki od četiri skalara množimo rezultat s $\varepsilon^3$. Za dovoljno malene pakete preostaju samo uređene n-torke s nultim zbrojem središta. Svi članovi istog stupnja imaju isti pozitivni faktor konvolucije od $n$ kopija $\varphi$ i istu Fourierovu normalizaciju. Međuizlazi na nenultim središtima konvergiraju po kontinuitetu simbola. Na nultom središtu u $g_0$ i $B_2$ prva brzina u advekciji je solenoidalna, pa izvod daje $O(\varepsilon)$ i projekcija je omeđena. U $S_3$ to ne treba pretpostaviti. Njegov nulti izlaz u **potpunoj** polarizaciji $DP(B_2)[S_3]$ nestaje po (23). Za fiksni rez između nule i jedinice nulti se izlazi izostavljaju s istim limesom. Dominirana konvergencija na konačnom broju kompaktnih produkata daje ista četiri predznaka. Valove je moguće i dilatirati iznad bilo kojeg zadanog fiksnog reza.

Za fiksan dovoljno mali $\varepsilon$ dobiveno je realno solenoidalno Schwartzovo polje. Množenjem pozitivnom konstantom osigurava se $Y(0)>0$ pri bilo kojem $\nu>0$ jer je $P$ kubičan, a $A$ kvadratan. Lokalna glatka NS evolucija zadržava navedene stroge predznake za dovoljno mali $h>0$. To pobija trenutačnu zabranu povoljnog odgovora. Ne dokazuje pozitivan neto saldo samog $B$ nakon viskoznosti, prolaz dobnog reza (35), dovršeno udvostručenje ni beskonačnu obnovu.

## 8. Povratak baš na (19a) i točka na kojoj dokaz staje

Ako se traži izvorni fazni faktor s modulom **prije** grupiranja po $\sigma$, zadržimo kompleksni integral i definirajmo
$$
 N_j^+(D)=R_j^{-1}\iint\left|
    \int_a^{t_{j+1}} W_D(\sigma,s)\mathcal J_{j,f^+}(s)\,ds\right|dp\,dq,\qquad
 A_j^v(D)=R_j^{-1}\int_D\|T(v_j)\|_\triangle\,dt.
$$
Iz (25), (32), (36) dobivamo izravno
$$
 |\tau_D A_j^v(D)-N_j^+(D)|
 \le e_j^0+C\sum_{i\le j}2^{i-j}\alpha_i,\qquad \sum_j e_j^0<\infty .    \tag{39}
$$
U $e_j^0$ ulazi i razlika između $T(v_j)$ i $T(u)$ iz §2.2. Za sumabilne $\alpha_i$ dobivamo sumabilnu apsolutnu pogrešku na **brojniku** (19a). Za ciljanu donju ogradu deficita na odabranom dijelu treba gornja ograda fazne cijene. U tom drugom smjeru može se u $C_j^{\rm phase}$ uvrstiti minimum od jedan i desne ograde za $\tau_D A_j^v$ podijeljene s $A_j^v$ kad je ono pozitivno. Pri nuli je $\tau_D=0$. Nije opravdano proglasiti pogrešku sumabilnom nakon dijeljenja, četvrte potencije i množenja s $\int_D(\beta a_0)^4G^3/R_j$.

**Zašto gruba cijena još ne zatvara dokaz.** Na $I_i$ je $\|v_i^+\|_\infty\le C R_i/\nu$ po (35) i ogradi brzine. Iz (34) i (37) slijedi samo
$$
 p_i(f^+)\le C R_i^2m_i/\nu^2.
$$
Čak za $m_i\asymp\nu^3/R_i$ ta gornja ograda raste kao $\nu R_i$, a njezin recipročni niz konvergira. Nije izvedena dodatna stopa poništavanja u $\chi_j^+$ ili u (39). To se ne može popraviti samim potencijama iz homogenosti. Pod NS skaliranjem $u_\lambda(x,t)=\lambda u(\lambda x,\lambda^2t)$ uz odgovarajuće skaliranje reza, $p_i(S_*)$ se množi s $\lambda$, $H_i$ dijeli s $\lambda$, a $\chi_j$ i $V_j$ ostaju isti. Skaliranje pojedinog prefiksa ne daje drugu epizodu na istoj putanji.

**OTVORENO.** Nakon svih apsolutno plaćenih doprinosa preostaje primljeni potpisani izvor
$$
 \operatorname{Re}\int_a^{t_{j+1}} W_D(\sigma,s)
 \sum_{l=1}^3 \mathfrak T\big(P_j B,\ldots,
       -P_j\Pi[(v_i^+(s)\cdot\nabla)B(s)],\ldots,P_jB\big)\,ds,
 \qquad s\in I_i .
$$
U svakom pribrojniku samo je $l$-to mjesto zamijenjeno. Indeks $i$ bira se prema vremenu izvora $s$. Za koeficijent jedan koristi se sumabilan niz $\alpha_i$. Za test (33) dovoljan je fiksan malen prag. Treba ograničiti koliko često ovaj dio istog tlaka stiže s konstruktivnom fazom nakon svih povrataka. Dovoljno bi bilo dokazati divergenciju recipročnog zbroja (33) za $f^+$, ili izravno dobiti gornju ogradu izvornog faznog brojnika iz (39) uz deficit na komplementu iz (19a). Nemamo takvu univerzalnu procjenu. Nijedan od tih dovoljnih uvjeta ne proglašavamo nužnim za regularnost.

**¾D₃ ostaje netaknuto.** Sve procjene izvora i normi služe za ograničavanje istoga rada. U potpisanom saldu po primatelju stoji samo jedna viskozna razlika.
