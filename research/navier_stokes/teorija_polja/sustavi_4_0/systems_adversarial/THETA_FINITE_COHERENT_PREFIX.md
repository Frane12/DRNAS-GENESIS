# NEMESIS · velika regeneracija, povrat faze i zamjena trojki na ℝ³

[CORE i neovisna ograda](THETA_SIGNED_REGENERATION.md) · [konstrukcija polaznog paketa, §6](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md) · [periodička provjera](theta/README.md)

## 1. COUNTEREXAMPLE · što se može ostvariti istodobno

Zadani su $\nu,E_*,K_0>0$, konačan $N\ge1$, $\eta>0$ i konačan $A>0$. Postoje glatki solenoidalni početni podaci na $\mathbb R^3$, $E(0)=E_*$, za koje na **jednom neforsiranom toku** postoje svi prvi dosezi do $t_N$ i za svaki $j<N$, $K_j=K_0 2^{2j/5}$ vrijedi
$$
 1<S_j<1+\eta/(j+1),\qquad \Theta_j(K_j,0)> A(j+1).
$$
Može se istodobno tražiti $E(0)-E(t_N)<\eta$ uz strogo padajuću energiju. Podaci se mogu uzeti neparni, pa je svaka potpuna nehelički zbrojena Fourierova trojka realna cijelim putem. Na odabranim otvorenim vremenskim intervalima postoje konstruktivni visokofrekvencijski paketi trojki, uz povrat istog paketa nakon negativnog rada te pomicanje pozitivnog prijenosa na druge pakete kako se prozor produljuje. Posljednja dva događaja mogu se zadati na glatkom prefiksu koji sadrži svih N dosega, bez zahtjeva da se oba dogode prije prvog dosega. U §4 objašnjena je razlika između paketa i jedne točke Fourierova prostora.

Ovo je kontratest uniformnom konačnom manjku ili konačnom maksimumu $\Theta$ samo iz navedenih podataka. Početni $Z_0$ nije uniformno omeđen. Nema tvrdnje o divergentnom nizu jedne evolucije. Strogi donji predznak za $S_j-1$ u nastavku se dokazuje zasebno, jer sama konvergencija prema jedinici ne daje predznak.

## 2. Puni paket s rastom

Pođimo od konstrukcije §6.1–6.2 na gornjoj poveznici. Za jasnoću navodimo i potrebnu kontrolu stabilnosti. Izaberimo nenegativnu parnu glatku kompaktnu amplitudu $a(X)$ jednaku 1 u velikoj kugli uz tanki prijelaz. Na brzom torusu Eulerov profil
$$
 V^0=(a\sin y,0,a\sin(x-at\sin y))
$$
ima srednju vrijednost $|\nabla V^0|^2$ jednaku $a^2+a^4t^2/4$. Izaberimo konačan T sa strogim premašajem $2^N$ za omjer integrala po X, po potrebi veći zbog §4. Zamijenimo $a\sin y$ sa $b=a e^{-\delta t}\sin y$ i treći član s rješenjem $w_t+b w_x=\delta\Delta w$, $w(0)=a\sin x$. Ovo je točno rješenje brze periodičke 3DNS s konstantnim tlakom. Za dovoljno malu fiksnu $\delta>0$ ostaje stroga margina. Konvergencija na fiksnom intervalu u svakom konačnom glatkom redu slijedi testiranjem diferencirane jednadžbe razlike, s izvorom $\delta\Delta w^0+(a\sin y-b)w_x^0=O_T(\delta)$ i ograničenim derivacijama koeficijenata, uključujući potrebne parametarske derivacije.

Za veliki L stavimo $v_L=\operatorname{curl}_{\mathbf x} C(t,\mathbf x,\mathbf x/L)$, $C=(0,\partial_x^{-1}w,-a e^{-\delta t}\cos y)$ s nul-srednjim primitivom u brzom x. Brzi curl je traženi profil. Ukupni curl je solenoidalan i neparan pod istodobnim obratom svih prostornih koordinata. U rezidualu neforsirane jednadžbe prije projekcije svaki preostali član ima sporu derivaciju $L^{-1}$. Za fiksni cijeli $m\ge5$ u normi
$$
 \|f\|_{X_L}=\|(1+|k|)^m\widehat f\|_1+L^{-3/2}\|f\|_{H^m}
$$
profil je uniformno omeđen, rezidual je $O_T(L^{-1})$. To slijedi sumiranjem brzih Fourierovih modova sa skaliranim glatkim sporim koeficijentima. Norma je produktna s uniformnom konstantom po konvoluciji, Leray je omeđen i operator $e^{\delta t\Delta}\Pi\operatorname{div}$ ima normu $O((\delta t)^{-1/2})$. Mild procjena razlike na podintervalu duljine $\lambda$ ima desno početnu razliku, $C\lambda/L$ i $C\sqrt{\lambda/\delta}(2\sup\|v_L\|_{X_L}+\sup\|u_L-v_L\|_{X_L})\sup\|u_L-v_L\|_{X_L}$. Fiksnim malim korakom i konačnom iteracijom dobivamo stvarno rješenje iz $v_L(0)$ s pogreškom $O_T(L^{-1})$. Za svaki fiksni L slijedi nastavak do T iz kontrole $H^m$. To je argument lokalne stabilnosti oko eksplicitnog profila. Tlak je puni Lerayev odziv. Posebno je $\|\nabla p\|_\infty=O_T(1/L)$ u ovim koordinatama jer je longitudinalni dio konvekcije profila longitudinalni dio reziduala.

Periodičkim usrednjavanjem $L^{-3}\|\nabla u_L\|_2^2$ ima traženi limes. Nakon promjene $w_*(t,x)=(\nu/\delta)u_L((\nu/\delta)t,x)$ viskoznost je $\nu$. Fiksirajmo tako dobiveni osnovni tok $w_*$ na $[0,T_*]$ uz strogi premašaj. Početni je $Y_*(0)$ moguće uzeti strogo negativan jer je brzi početni kubik prosječno nula, a disipacija strogo pozitivna. Za sljedeći korak dovoljan je i izravan račun skaliranja člana $Y(0)_+/R_j^2$ s tim odabirom.

## 3. Strogi predznak uz fiksnu energiju

Skalirajmo visoki paket kao $H_s(t,x)=s w_*(s^2t,sx)$, $0\le t\le T_*/s^2$. Njegovi $E,Z,Y$ skaliraju se kao $s^{-1},s,s^3$. Za svaki od konačno mnogo fiksnih rezova K vrijedi **uniformno po tom vremenu**
$$
 Q(P_{>K}H_s)-Y(H_s)=O_N(s^{-1}). \tag{1}
$$
Naime $\widehat w_*$ je uniformno omeđen na fiksnoj kugli oko nule. Početni podatak je u $L^1$, a mild integral za $|k|\le1$ omeđen s $C|k|\int_0^{T_*}\|w_*\|_2^2\,dt$ zbog divergencije. Stoga $\widehat H_s=s^{-2}\widehat w_*(s^2t,k/s)$ ima na svakoj takvoj fiksnoj K-kugli red $O_N(s^{-2})$. Niski gradijent u $L^\infty$ je $O_N(s^{-2})$, pa teleskopiranje kubika stoji $O_N(s^{-2})Z(H_s)=O_N(s^{-1})$. Niska disipacija je $O_N(s^{-4})$.

Uzmimo realan neparan solenoidalni Schwartzov podatak $b_0$ s potporom transformata u prstenu unutar $0<|k|<K_0/2$, energije $E_*/2$. Primjer je imaginarni $i(k\times e)\phi(|k|)$ s realnim glatkim radijalnim rezom i normalizacijom. Po potrebi okrenimo predznak tako da $P(b_0)\le0$. Za njegov stvarni kratki tok g vrijedi za svaki zadani K
$$
 [Q(P_{>K}g)-Y(g)](0)=D(b_0)-P(b_0)>0.
$$
Kontinuitet čuva uniformnu strogu marginu na kratkom intervalu i za početne amplitude blizu 1.

Za dovoljno veliki fiksni s i potom velik razmak D odaberimo jedan početni podatak
$$
 u_0=H_s(0)+c_{s,D}\,[b_0(\cdot-De_1)+b_0(\cdot+De_1)] .
$$
Pozitivan korijen jednadžbe energije $E(u_0)=E_*$ postoji i teži $\sqrt{1-E(H_s(0))/E_*}$ za $D\to\infty$ po ortogonalnosti udaljenih translacija u limesu. To je blizu 1 za veliki s.

**Zašto je ovo jedna putanja.** Za fiksni s usporedimo točno rješenje sa zbrojem triju kratkih rješenja s odgovarajućim početnim amplitudama. Rezidual tog zbroja nakon projekcije je Lerayeva divergencija njihovih križnih produkata. Njihove $H^m$ norme teže nuli uniformno na zajedničkom kompaktnom intervalu. To slijedi aproksimacijom kompaktnih skupova trajektorija konačnim mrežama glatkih kompaktnih funkcija, kontinuitetom u amplitudi i algebrom $H^m$. Mild procjena s integrabilnom jezgrom $t^{-1/2}$ na konačno mnogo malih intervala daje postojanje i $o_D(1)$ pogrešku stvarnog rješenja u $C_t H^m$. Veličina potrebnog D smije ovisiti o s. I nakon oštrog reza imamo kompaktne skupove u $H^m$ jer maska komutira s translacijom. Križne kvadratne kontrakcije teže nuli slabom ortogonalnošću, kubične istom aproksimacijom. To opravdava aditivnost u limesu za $Z,Y,Q(P_{>K}\cdot)$, bez pretpostavke nezavisnih fluida na konačnom D.

Po (1) i strogoj margini oba niska paketa, nakon izbora s i D vrijedi
$$
 0<c_N\le Q(P_{>K_j}u(t))-Y(t)\le C_N
$$
na cijelom prozoru. I dalje imamo strogi premašaj, $Z_0\asymp s$, $\sup Z=O_N(s)$ i $Y(0)<0$. Integracija na stvarnim prvim dosezima daje $0<S_j-1\le C_N s^{-3}$. Energijska cijena je $O_N(1/s)$. Po (4) iz [CORE](THETA_SIGNED_REGENERATION.md), $m_j\le O_N(1/s)$ i $C_j=O_N(1/s)$ daju traženi rast $\Theta_j$. **Posljednji korak koristi donju ogradu**. Ne predstavlja neovisan gornji rezultat. Nasuprot tome, konstrukcija strogog predznaka i kontrola cijene prethode korištenju te ograde.

## 4. Faza i stvarna obnova

Jedinstvenost za transformaciju $u(t,x)\mapsto-u(t,-x)$ čuva neparnost, pa su kartezijevi koeficijenti čisto imaginarni. Svaki kompleksni uređeni rad $\widehat{Lu}(r)\cdot[\hat u(p)\times\hat\omega(q)]$ je realan za $p+q+r=0$. Faza je 0 ili $\pi$ dok rad ne postane nula. To isključuje univerzalnu obveznu rotaciju svih potpunih faza. Pojedinačni helički kanali mogu se ipak okretati.

Za eksplicitni test u brzoj jezgri uz $a=1$ pišimo vertikalni mod $e^{ix+iny}$ kao $c_n=(2i)^{-1}(-1)^n J_n^{\rm Bes}(t)$, gdje su $J_n^{\rm Bes}$ Besselove funkcije prve vrste. To slijedi iz $\sin(x-t\sin y)$. Jednadžba $c_n'=(c_{n+1}-c_{n-1})/2$ daje neto primanje energije moda $n+1$ od n jednako $-\Re(\bar c_{n+1}c_n)/2=J_n^{\rm Bes}J_{n+1}^{\rm Bes}/8$ po jednoj kompleksnoj grani. Povrat u n je suprotan, smicanje ne prima rad, a potpuni enstrofijski prijenos je isti broj puta $2n+1$. Predznak za $n=0$ je redom $+,-,+$ u $t=1,3,5$ po isprepletenosti i položaju prvih nula (ili po redovima potencija). Za bilo koji konačan broj različitih n uzastopne prve nule $j_{n,1}$ rastu neograničeno. U $t\in(j_{n,1},j_{n+1,1})$ veza n je negativna, a sljedeća je pozitivna. To daje zamjenu, bez pretpostavke valne rezonancije.

Za prijenos na ℝ³ uzeti disjunktne Fourierove kugle polumjera manjeg od $1/4$ oko tri nositelja $(1,n,0),(0,1,0),(-1,-n-1,0)$ i konjugate. Zbrojiti sve položaje. Za svaki unaprijed konačan popis vremena sa strogim predznakom, taj rad podijeljen s $L^3$ teži integralu brzog rada u X. Naime na svakom izabranom nositelju rez u limitu zadržava sav taj spori koeficijent jer se njegov transformirani profil sužava kao $1/L$. Ostali nestaju u skaliranom $H^m$ i Fourierovu ponderiranom $L^1$ po dominiranoj konvergenciji. Kontrola pogreške u $X_L$ daje isto za stvarni tok kroz dva $L^2$ i jedan $L^\infty$ faktor. Najprije je prijelazni volumen amplitude dovoljno malen prema platou, zatim $\delta$ dovoljno mala, potom L velik. Tako ostaju strogi znakovi i na malim intervalima oko odabranih vremena. Nakon skaliranja kugle se množe sa s i sve su iznad svih traženih rezova. Dva udaljena paketa imaju na tim kuglama omeđen kubni rad prema $O(s^3)$ skaliranju rada jezgre, a pogreška spajanja za fiksni s ide u nulu. To dokazuje obnavljanje i zamjenu na **istim prozorima frekvencija**. Ne jamči da je isti pojedinačni trojac prošao sva tri predznaka. Trajanje u fizičkom vremenu skraćuje se skaliranjem.

## 5. Granica faznog testa

Za vremenski fiksnu heličku bazu $ik\times h_k^\sigma=\sigma |k|h_k^\sigma$, $a_k^\sigma=\bar h_k^\sigma\cdot\hat u(k)$, točno vrijedi
$$
 \dot a_k^\sigma=-\nu|k|^2a_k^\sigma+
 \bar h_k^\sigma\cdot\Pi_k\widehat{u\times\omega}(k).
$$
Za izabrana tri predznaka uz $\lambda_i=\sigma_i |k_i|$ potpuni ciklus ima energetske koeficijente proporcionalne
$(\lambda_3-\lambda_2,\lambda_1-\lambda_3,\lambda_2-\lambda_1)\det(h_1,h_2,h_3)a_1a_2a_3$.
Zbroj i skalarni produkt s $\lambda$ su nula. S $|k_i|^2$ dobivamo kompleksni enstrofijski rad T tog ciklusa (standardni Fourierov faktor i mjera kao u [faznom radu](MIDDLE_CORE_RESONANCE_TRIAD_PHASE_AND_REGENERATION.md)). Za $T\ne0$ fazna brzina je $\Im(\bar T\dot T)/|T|^2=\sum_i\Im(\dot a_i/a_i)$. Na nulama računati $\dot T$ po trima zamjenama bez dijeljenja. Izravno toplinsko prigušenje $-\nu\sum |k_i|^2 T$ ne rotira fazu. Za pravokutnu periodičku diskretizaciju [skripta](theta/phase.py) računa potpune cikluse bez dodatnog dijeljenja sa šest jer su neuređene trojke već navedene jednom, a svaki koeficijent spaja oba poretka donora.

**OPEN.** Konačna koherencija, rast širine, pozitivan $J'$ i mali energetski trošak ne daju univerzalnu zabranu. I dalje treba ograničiti potpis (12) na jednoj evoluciji, uključujući prijelaz među različitim prostornim jezgrama. Rezultati o neparnosti ne jamče zaključavanje svih heličkih faza ni univerzalno slab tlačni povrat.
