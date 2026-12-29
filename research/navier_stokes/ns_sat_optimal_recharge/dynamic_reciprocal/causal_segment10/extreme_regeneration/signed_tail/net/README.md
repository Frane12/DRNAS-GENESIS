# DRNAS · Što je pokriveno do reza T

[Izvorni (7)](../README.md#5-koja-vremena-još-mogu-dati-pozitivan-neplaćeni-višak) · [Prethodni izvod (D)](../cuts/README.md#genesis--što-se-može-ukloniti-prije-povratka) · [Novi presjeci](principal.csv) · [Događaji i kontrole](events.csv) · [Kontrola §5](section5.csv) · [Graf](balance.png)

Polazište je [56c54223](https://github.com/Frane12/DRNAS-GENESIS/commit/56c5422381bd7de5d12cca1cd49ffbd247aa39fb). Radimo na jednoj glatkoj putanji neforsiranog 3DNS na $\mathbb R^3$, do proizvoljnog $T<T_*$ za fiksan konačan horizont $T_*$. Rezerva $3D_3/4$ ostaje netaknuta.

**Novi rezultat.** Na gotovo svakoj razini enstrofije koja na rezu još nije vraćena, svi ostali prolazi tom razinom već su se dogodili. To dopušta zbroj s predznakom na istoj razini prije procjene. Jednadžba (J) uklanja mali pozitivni dio tog zbroja uz cijenu traženog reda i sužava raspon visokih palinstrofija na zadnjem silasku. Veći potpisani višak ostaje otvoren. Periodički računi ispod ilustriraju razliku između pokrića do T i pokrića na kasnijem povratku.

## CORE · Jedan cilj i dvije disjunktne domene

Pišemo $U=\|u\|_2^2$, $Z=\|\nabla u\|_2^2$, $U'=-2\nu Z$, $M=\max_{s\le t}Z(s)$, $y=Z/Z_0$, $X=M/Z_0$, $W=1+\log X$, $w=1/W$, $r=U_0/U$. Slijedimo [izvorne definicije](../README.md) za pozitivne $b,c_1,c_2$,
$$
 F=c_1X^{2/5}(1+y)+c_2(1+y)^{5/4}r^{1/4},\quad
 \bar F=F|_{y\mapsto X},\quad C=\min(F,c_1X^{2/5}(1+X^{1/5})+c_2r^{1/4}).
$$
Za $G=(u\cdot\nabla)u$, $g=|G|$, $e=G/g$ na $g>0$ i $A=\nabla u$ postavimo
$$
 \begin{aligned}
 &(D_t-\nu\Delta)G=-\operatorname{div}
 [\nabla p\otimes u+u\otimes\mathbb P G+2\nu AA^\top],\\
 &\sigma=-e\cdot[(\nabla^2p)u+A\nabla p+AG+
              2\nu\textstyle\sum_k(\partial_kA)\partial_k u],\qquad
 N=\nu g|\nabla e|^2 .
 \end{aligned}
$$
Koristimo $l_f=[\log((g+b)/(f+b))]_+$, $S_f=\int(g-f)_+$, $E_f=\int_f^\infty S_\lambda\,d\lambda/(b+\lambda)$, $v_f=f'S_f/(b+f)$, $d_f=\nu\int_{g>f}|\nabla g|^2/(b+g)+\int l_fN/4$. Neka su $H=E_C-E_F$, $\Delta E=E_F-E_{\bar F}$ te
$$
 \mathcal B(H)=w(T)H(T)-\int_0^T H\,dw .
$$
Za [gustoću K iz audita](../../CORE_GENESIS_SIGNED_EXCESS_12_5.md) je $m=\min(K_+,\nu\sqrt{Z_0/U_0}\,g^{3/2}/\sqrt Z)$, $P_m=\int_0^T w\int m$ i $I_R=\int_0^T w\int(K-m)$.

**Jedini cilj za sve rezove** (s terminalnim članom potrebnim za prijenos na izvorni $J_F$) jest
$$
 \boxed{\Gamma(T):=I_R(T)+w(T)\Delta E(T)
       \ \le\ C_{\rm data,T_*}\underbrace{\nu^2[1+\log(1+\log X(T))]}_{b_*(T)}} .
 \tag{G}
$$
Konstanta smije ovisiti o početnom polju, viskoznosti, fiksnim razinama, parametrima dokaza i horizontu. Ne smije ovisiti o T, broju prolazaka ili budućem rekordu. Prema [potpisanom prijenosu](../../record_price/SIGNED.md) na rekordima je uz jaču nužnu divergenciju dovoljan konačan koeficijent. Kvadratnokorijenska pogreška plaćenih maski ne mijenja vodeći koeficijent. Mjerimo i $I_R$ bez terminalnog dodatka.

### Stope u (7)

Pišimo $C'/(b+C)=\rho+\xi(\log y)'$ uz $\xi=0$ na grani drugog argumenta minimuma, a $\xi=y\partial_y F/(b+F)$ na $C=F$ ispod te grane. U $\rho\ge0$ ulaze derivacije X i U uz fiksni y. Na jednakosti se uzima druga grana. Uz
$$
 \dot\tau=Z^2/\nu^3,\quad a=\nu^4\|\Delta u\|_2^2/Z^3,\quad
 p_*=\nu^3\langle\Delta u,G\rangle/Z^3,\quad (\log y)'=2\dot\tau(p_*-a),
$$
$$
 \theta=w\log\left(1+\sqrt{\frac{y^3}{X^{2/5}(1+\min(y,X^{1/5}))}}\right),
 \quad\mathcal S=\kappa\int_y^X\theta(v,X)\frac{dv}{v},
$$
točna zajednička kontrakcija s korekcijama glasi
$$
 \begin{aligned}
 \mathcal G&= w\left[\int l_C(\sigma-3N/4)
   -\nu\int_{C<g\le F}\frac{|\nabla g|^2}{g+b}
   -\tfrac14\int(l_C-l_F)N-\rho S_C\right],\\
 \mathcal A&=\mathcal G+
 2\nu^2\dot\tau\left(\kappa\theta\,1_{Z<M}-w\xi S_C/\nu^2\right)(p_*-a),\\
 \Pi&=\min(\mathcal A_+,K_3\nu^2\dot\tau/y),\qquad
 \mathcal A=w(E_C'+d_F)-\nu^2\mathcal S'.
 \end{aligned}                                                    \tag{1}
$$
Divergencija djeluje na drugi indeks. Prostor se integrira po dijelovima prije podjele. Posljednji redak slijedi iz pune entropijske bilance i $-\mathcal S'=\kappa\theta\,1_{Z<M}(\log y)'$ gotovo svuda. Kad je $Z<M$ pri rastu, korekcija se mora vratiti s njezinim stvarnim predznakom.

Za preciznost navodimo maske iz (7) i (D). Koristimo iste fiksne $a_0,\kappa,K_3$ iz [dokaza (4)–(7)](../README.md) i gornju ocjenu $\Phi-\Phi_-$ potpisanog integrala po razinama iz njegove jednadžbe (3), uključujući negativni dio. Neka su $C_0=c_1X^{2/5}+c_2r^{1/4}$, $\theta_0=\min(1,\sqrt{y^3/(WX^{2/5})})$ i
$$
 \begin{aligned}
 \chi_0&=\min(a^{1/4},c_1 y^3a^{5/4}/[W(b+C_0)])
               +1_{Z<M}\theta_0(p_*-a)_+,\\
 \Psi_D&=\Phi-\Phi_- -w\rho S_C/(\nu^2\dot\tau),\\
 \Psi&=\Psi_D+2(\kappa\theta\,1_{Z<M}-w\xi S_C/\nu^2)(p_*-a),\\
 \mathcal O_1&=\{a<a_0,\ y^5>WX^{2/5},\ y\chi_0>1,\
                   y^2>WX^{1/5},\ y\Psi>1\}.
 \end{aligned}
$$
Definirajmo
$$
 Y_T(s)=\max_{s\le t\le T} y(t),\quad
 D_T=\{s\in[0,T]:y(s)=Y_T(s),\ y'(s)<0\},\quad
 N_T=[0,T]\setminus D_T .
$$
$D_T$ može biti nepovezan. Obuhvaća zadnje preostale silaske, a ne sve trenutke $Z<M$. U strogom silasku od rekorda do reza to je cijeli taj silazak. Pri djelomičnom povratku iz njega ispadaju već vraćene razine. Vrijednost na samom T nema utjecaj na vremenski integral. Na rekordnom kraju $D_T$ je prazan do nul-skupa.
$$
 \mathcal V_T=D_T\cap\{y^2>WX^{1/5},\ y\Psi_D>1\}
 \cap\left(\{a<a_0\}\cup\{y>X^{1/5},\ a_0\le a<(1+\log y)^2\}\right).
$$
Pozitivni dijelovi ostaju na **disjunktnim** skupovima $N_T\cap\mathcal O_1$ i $\mathcal V_T\subset D_T$. Sama $\mathcal O_1$ ne mora biti disjunktna s $D_T$. Negativni dijelovi ostaju na cijelom $N_T$ odnosno $D_T$.

### Gdje je terminalni član

Po (A)–(C) [intervalnog izvoda](../cuts/README.md) vrijedi
$$
 \begin{aligned}
 \Gamma(T)&=\int_0^T j(s)\,ds,\qquad
 j=w\left[\int l_F(\sigma-3N/4)-v_F-\int m\right],\\
 &=H(0)+\int_0^T\mathcal A+\nu^2\mathcal S(T)-\mathcal B(H)-P_m .
 \end{aligned}
$$
U prvom retku je već integrirano $w(\Delta E)'$, s $\Delta E(0)=0$ i $\Delta E\,dw=0$. Stoga se $w(T)\Delta E(T)$ više ne dodaje. Razlika H zadržava memoriju. Uvedimo $J_\xi=\int_{D_T}w\xi S_C|d\log y|$. Po pravilu za obrnuti maksimum, $Y_T'=1_{D_T}y'$ gotovo svuda, $X(s)=X(T)$ na $D_T$ gotovo svuda i
$$
 \int_{D_T}\mathcal S'=\mathcal S(T),\qquad
 \int_{N_T}\mathcal S'=0 .
$$
Zato su sljedeća **dva zapisa iste bilance** jednaka
$$
 \begin{aligned}
 \Gamma(T)
 &=\underbrace{\int_{N_T}\mathcal A}_{B_N}
  +\underbrace{\int_{D_T}\mathcal G}_{B_D}
  +J_\xi+H(0)-\mathcal B(H)-P_m\\
 &=\underbrace{\int_{N_T}j}_{\Gamma_N}
  +\underbrace{\int_{D_T}j}_{\Gamma_D}.
 \end{aligned}                                                     \tag{2}
$$
Sada je i $\nu^2\mathcal S(T)$ već uračunat. Raspodjela unutar drugog retka slijedi iz $j=\mathcal A+\nu^2\mathcal S'-wH'-w\int m$. Pri rezanju po nepovezanim skupovima koriste se stvarni integrali $wH'$, bez izmišljenih krajeva. $B_N$ i $B_D$ su neovisni o $\kappa$ jer na $N_T$ korekcija integrira u nulu. Desni dodatak uz njihov zbroj nije proizvoljna konstanta.

Uz $f_-=\max(-f,0)$ uvedimo izvorni suženi par
$$
 n=1_{\mathcal O_1}(\mathcal A_+-\Pi)-\mathcal A_-,\qquad
 d=1_{\mathcal V_T}\mathcal G_+-\mathcal G_-,\qquad
 S_N=\int_{N_T}n,\quad S_D=\int_{D_T}d .
$$
Iz (D) točno slijedi
$$
 \Gamma=H(0)-\mathcal B(H)-P_m+S_N+S_D+
 \underbrace{\int_{N_T}\Pi+\int_{D_T\setminus\mathcal V_T}\mathcal G_++J_\xi}_{P(T)} .
 \tag{3}
$$
$0\le P(T)\le C_{\rm data,T_*}\nu^2$ po [procjeni na rezu](../cuts/README.md). Primjerice, $J_\xi\lesssim\nu^2 w(T)$ jer $\xi$ djeluje samo na $y<X^{1/5}$, gdje je $w\xi S_C/\nu^2\lesssim w y/X^{1/5}$ i svaka razina silaska broji se jednom. Na rekordnom završetku (3) vraća (7) s točnim početnim članom. Odbacivanje P je dopušteno samo uz prijenos na poznatu gornju konstantu.

## GENESIS · Pokriće bez budućeg dijela putanje

### Ranije raspoloživi doprinos

Za običan silazak od zadnjeg rekorda u vremenu p do T vrijedi $\Gamma_N=\Gamma(p)$ i $\Gamma_D=\int_p^T j$. Desna strana (G) tada je konstantna u T. Ako je ograda vrijedila u p, preostalo je $C_{\rm data,T_*}b_*(p)-\Gamma(p)$. Točan manjak u T za pretpostavljeni koeficijent $c\ge0$ jest
$$
 E_c(T)=\big[\Gamma_D+\Gamma_N-cb_*(T)\big]_+ .
$$
Za nepovezani $D_T$ konačni manjak ima isti oblik. Međutim, nisu svi članovi $N_T$ nužno raniji od svih članova $D_T$. Za zahtjev na **svakom** rezu do T mora se pratiti $\sup_{s\le T}E_c(s)$ s podjelom do svakog s. Točno koji se dio salda u trenutku u vidi tek kasnije daje, za $u\le v\le T$ u istom padu i povratku bez rasta M,
$$
 \Gamma(u)-\Gamma(v)
 =w(E_F(u)-E_F(v))-\int_u^v w d_F+P_m(v)-P_m(u).
 \tag{4}
$$
Na primjer, ako je $E_c(u)>0$ i $E_c(v)=0$, višak na ranijem rezu ostaje $E_c(u)$. Naknadno pokriće ne mijenja raniji uvjet. Identitet (4) nije korišten unatrag za dokaz ocjene pri ranijem rezu.

Postoji i ograničenje koliko raniji predznak uopće može pomoći. Iz entropijske jednakosti
$$
 \Gamma(T)=w(T)E_F(T)+\underbrace{\int_0^T w d_F-\int_0^T E_F\,dw}_{L(T)}
                  -E_F(0)-P_m(T).
 \tag{5}
$$
$L$ je neopadajući. Konkretno, za svaki prefiks
$$
 [-\Gamma(p)]_+\le E_F(0)+P_m(p)
 \le E_F(0)+C\nu\sqrt{Z_0/U_0}\,[U_0-U(p)]/(2\nu).
$$
Zato negativni **ukupni** saldo svih vremena prije početka zadnjeg silaska može pokriti samo konačan iznos neovisan o visini rekorda. Ovaj zaključak ne ograničava zbroj odvojenih negativnih dijelova na proizvoljnom skupu. Velik pozitivan prirast na cijelom zadnjem intervalu ne može se automatski platiti prošlim negativnim saldom.

### Zbrajanje na istoj razini enstrofije

Pišimo $x=\log y$, $\ell=\log X(T)$. Za gotovo svaki $v\le\ell$ neka su
$$
 p_N(v)=\sum_{\substack{s\in N_T,\,x(s)=v\\x'(s)\ne0}}
       \frac{n(s)}{\nu^2|x'(s)|},\qquad
 p_D(v)=\sum_{\substack{s\in D_T,\,x(s)=v\\x'(s)\ne0}}
       \frac{d(s)}{\nu^2|x'(s)|},\quad p(v)=p_N(v)+p_D(v).
$$
U $p_D$ postoji najviše jedan član gotovo svuda, pri zadnjem silaznom prolazu kroz v za $x(T)<v<\ell$. Svi prolazi koji daju $p_N(v)$ tada su **raniji**. Zaista, kad bi poslije zadnjeg silaznog prolaska razina bila dosegnuta opet, ili bi bila nadmašena ili bi postojao tangencijalni kontakt. Prvo proturječi definiciji $Y_T$, a kritične vrijednosti i krajevi imaju mjeru nula. Time je $\min((p_D)_+,(p_N)_-)$ pokriće do T na istoj razini, s punim saldom prethodnih prolazaka. Ne smije se ista negativna masa upotrijebiti za sljedeću razinu. Ovo je mjera kompenzacije nakon izdvajanja P iz (3), a za sirovi par isti argument vrijedi zamjenom $n,d$ sa $\mathcal A,\mathcal G$.

Jednodimenzionalna koarea primijenjena zasebno na oba predznaka daje
$$
 S_N+S_D=Z_c+\nu^2\int_{-\infty}^{\ell}p(v)\,dv,\qquad
 Z_c=\int_{\{x'=0\}}n(s)\,ds .
$$
Kritični dio nije zanemaren u promjeni varijable. Na glatkoj netrivijalnoj grani 3DNS na $\mathbb R^3$ je $Z_c=0$. Kratko opravdanje je lokalna vremenska analitičnost. Obnovimo blago rješenje u pozitivnom vremenu iz $H^m$, cijeli $m\ge3$, u malom kompleksnom sektoru $|\arg z|<\pi/4$. Toplinski operator s Lerayevom projekcijom i jednom derivacijom ima normu $\lesssim(\nu |z|)^{-1/2}$ na $H^m$. Uz algebru $H^m$ bilinearni Duhamelov integral duž dužine od 0 do z ima normu $\lesssim (|z|/\nu)^{1/2}$ puta umnožak dviju supremum normi. Picardova kontrakcija u omeđenim holomorfnim funkcijama za mali radijus daje lokalno holomorfno rješenje. Jedinstvenost na realnoj osi i restart malo ranije daju realnu analitičnost u svakoj unutarnjoj točki, pa i za Z. Stalan pozitivan Z na intervalu značio bi stalan Z na cijelom maksimalnom intervalu. Lokalna $H^1$ teorija s omeđenim $U+Z$ isključuje konačan kraj, a $U'=-2\nu Z$ isključuje takav globalni tok. Nule $Z'$ su stoga izolirane u unutrašnjosti. Isti izvod uz ostavljen $Z_c$ vrijedi bez tog argumenta.

Za $v\le0$ je $p(v)\le0$ jer obje pozitivne maske zahtijevaju $y^2>WX^{1/5}$. Za $0<v\le\ell$ uzmimo
$$
 h_T(v)=\frac{1}{1+v}+\frac{1+\log W(T)}{W(T)},\qquad
 R_T(v)=p(v)-\min(p(v)_+,h_T(v)).
$$
Tada je $R_T=(p-h_T)_+-p_-$ i $\int_0^\ell h_T\le1+2\log W(T)$. Reže se **tek zajednički** pozitivni saldo, a ostaje cijeli negativni. Za svaki T slijedi
$$
 \boxed{\begin{aligned}
 \Gamma(T)\le{}&C_{\rm data,T_*}\nu^2+\nu^2[1+2\log W(T)]\\
 &-\mathcal B(H)-P_m(T)
   +\nu^2\int_{-\infty}^{0}p(v)\,dv+\nu^2\int_0^\ell R_T(v)\,dv .
 \end{aligned}}                                                   \tag{J}
$$
Za jednakost prva dva člana desno zamjenjuju se s $H(0)+P(T)+\nu^2\int_0^\ell\min(p_+,h_T)$. Dakle za (G) ostaje točno **drugi redak (J)** odozgo ograničiti s $O_{\rm data,T_*}(b_*(T))$. Nema pretpostavke da su pojedini integrali mali. Samo prepisivanje u razine ne bi dalo tu ogradu.

Dodatno, za $p_D>0$, $a\ge a_0$ na odgovarajućem prolasku, vrijedi $|x'|\ge a\dot\tau$. Po [logaritamskoj ocjeni prije (4)](../README.md) i $X(s)=X(T)$,
$$
 (p_D)_+\lesssim \frac{1}{W(T)}\,
 \frac{\log(1+c e^{3v}a)}{\sqrt a}.
$$
Stoga čak na $v>0$ s $\sqrt a\ge (1+v)/(1+\log W(T))$ taj je dio $\lesssim h_T(v)$, jer je $\log(1+a)/\sqrt a$ omeđeno. Ako je $p_N\le0$ na tim razinama, cijeli pozitivni saldo ondje košta najviše reda (G). Ako je $p_N>0$, ocjena pokriva samo prirast od silaska. Konstanta u rezu $h_T$ može se povećati za fiksan faktor podataka. Prethodna granica za ovaj argument bila je $\sqrt a\ge1+v$. Ovo ne rješava sporije silaske ni višestruke prolaze na kojima su oba doprinosa pozitivna.

**Prvi gubitak predznaka.** U [izvodu (2)–(4)](../README.md) najprije se gubi raspored pozitivnih vrhova primitiva po akceleracijskim razinama. Pri zamjeni $D(\lambda)\le(\nu^2\dot\tau)^{-1}\int_{g>\lambda}\sigma_+$ gubi se zajedničko djelovanje $\sigma-3N/4$ i razlike disipacija. Ako se ta ocjena prenese na preostali zbroj prije kompenzacije, za $a\sim1$ i $y\sim X$ ostaje red $\nu^2\dot\tau=Z^2/\nu$. Tada je dostupna slabija bezuvjetna ocjena $\Gamma\le C_{\rm data,T_*}\nu^2(1+\nu^{-3}\int_0^T Z^2\,ds)$ iz [prethodnog izvoda](../cuts/README.md). Kinetička jednakost ograničava samo $\int Z$. Fizička rezerva nije korištena.

## NEMESIS · Izmjerena kompenzacija

**Postojeći test.** Na [putanji §5](../cuts/README.md) je $X=w=1$, $D_T=[0,T]$ do nul-skupa, $N_T$ prazan i $\xi=0$. U [svih 1.537 presjeka](section5.csv) je $B_N=0$, a $B_D$ je integral $\mathcal A_0$ iz prethodnog rada. Na 384² pri 0,45 dobivamo $B_D=-0{,}0563655210$, $\Gamma=-0{,}0201730879$ iz izravne lijeve strane umanjene za $P_m$ i $b_*=0{,}0121$. Rekonstrukcija iz K s rubom daje −0,0201746380. Razliku objašnjava potpisani defekt §5. Maksimum cilja je 0 pri T = 0. U tom primjeru nema druge grane za test pokrića.

### Dva dodatna periodička testa

Zato smo dodali dvije zasebne putanje s rastom, silaskom i povratkom. Birane su nakon izvidnih izračuna kako bi prikazale različite predznake. Ne spajamo njihove vremenske nizove. Radi se o posebnim rješenjima punih neforsiranih jednadžbi na torusu, s periodičkim sredinama, a ne o podacima s hipotetske singularne grane na $\mathbb R^3$. Tlak je ovdje prostorno konstantan. Test ne može provjeriti kompenzaciju s netrivijalnim tlačnim Hessianom.

U koordinatama $\zeta=x-dt$, $\eta=y_{\rm coord}-ct$ stavimo
$$
 u=(d+V,c,h),\quad V=e^{-\nu t}\sin\eta,\qquad
 h=\Re\sum_{k\in\{6,1\}} e^{ik\zeta}f_k(\eta,t).
$$
Ovo je nestlačivo i neovisno o trećoj koordinati, s tri komponente. Parametri su $\nu=0{,}001$, $b=0{,}03$, $c_1=0{,}045$, $c_2=0{,}035$, $f_6(\eta,0)=0{,}48e^{-0{,}8i\sin\eta}$ i $f_1(\eta,0)=e^{4i\sin\eta}$. Putanja A ima $(c,d)=(0{,}17,0)$, a B $(0{,}20,1{,}30)$. To su različiti Galilejevi pomaci iste osnovne dinamike. Z je jednak, dok se U, G i mjereni funkcionali mijenjaju. Te dvije putanje nisu međusobne kontrole točnosti.

Slijedi $h_t+Vh_\zeta=\nu(h_{\zeta\zeta}+h_{\eta\eta})$ u pomičnim koordinatama. Za Fourierov koeficijent $f_{k,l}$ vrijedi
$$
 f'_{k,l}=-\nu(k^2+l^2)f_{k,l}+
 \tfrac{k}{2}e^{-\nu t}(f_{k,l+1}-f_{k,l-1}).
$$
Početni koeficijenti dolaze iz Besselova razvoja. U fizičkom sustavu
$$
 G=(cV_\eta,0,(d+V)h_\zeta+c h_\eta),\quad
 \sigma=e_3(-cV_\eta h_\zeta-2\nu V_\eta h_{\zeta\eta}).
$$
Ovdje $e_3$ označava treću komponentu smjera $G/g$. [Kod kvadrature](quadrature.cpp) zasebno računa oba člana, kutnu reakciju, obje razlike disipacije, brzine pragova i m prije prostornog usrednjavanja. Zadržane su i nulte tlačne komponente prema egzaktnoj jednadžbi polja.

Na glavnoj putanji $Z_0=9{,}184064$, prvi minimum je oko 0,425815 i prvi povratak oko 0,882345. Zadnji rekord prije glavnog pada je pri $p=2{,}841510205$, $X=1{,}441778391$. Dno je pri $q=6{,}605732753$, $y=0{,}548380787$, a povratak pri $r=12{,}218260005$. Zadnji silazak je interval $[p,q]$. Za $p<T\le q$ imamo $D_T=[p,T]$ do nul-skupa. Za $q<T<r$ je $D_T=[p,s(T)]$, gdje je $s(T)$ raniji trenutak na silasku s $y(s(T))=y(T)$. Za $T=r$ je $D_T$ prazan. Nijedan integral ispod ne koristi vrijednosti poslije reza. Plohe prijelaza i krajnja vremena identificirani su iz izračunate putanje. Interpolacija za $s(T)$ pripada već završenom silasku.

![Pokriveni dio do reza](balance.png)

### Doprinosi punom cilju

Glavna mreža je 384². Tijekom cijelog posljednjeg pada i povratka $b_*(T)=1{,}311796966\cdot10^{-6}$ u odabranim periodičkim jedinicama. Stupac $\Gamma$ izračunat je izravno iz testa na F. Dva su doprinosa iz zadnjeg retka (2), s rubom uračunatim jednom.

| Putanja | T | $\Gamma_D$ | $\Gamma_N$ | $\Gamma$ | $B_D+B_N$ prije preostalih članova |
|---|---:|---:|---:|---:|---:|
| A, početak | 2,841510 | 0 | −0,109926 | −0,109926 | −0,022704 |
| A, unutra | 4,518460 | +0,191811 | −0,109926 | +0,081885 | −0,011288 |
| A, dno | 6,605733 | +0,338402 | −0,109926 | +0,228476 | +0,017033 |
| A, povratak | 12,218260 | 0 | +0,279752 | +0,279752 | +0,234742 |
| B, početak | 2,841510 | 0 | −0,425762 | −0,425762 | −0,303139 |
| B, unutra | 4,486449 | +0,247148 | −0,425762 | −0,178614 | −0,405028 |
| B, dno | 6,605733 | +0,462361 | −0,425762 | +0,036599 | −0,408525 |
| B, vrh nakon dna | 7,124392 | +0,446806 | −0,405446 | +0,041360 | −0,396221 |
| B, povratak | 12,218260 | 0 | −0,026412 | −0,026412 | −0,218066 |

**Sirova kontrakcija.** Na A pri q je $B_D=+0{,}039737284$, $B_N=-0{,}022704080$. Prethodni saldo pokriva dio rasta, ostaje $+0{,}017033204$. Na B pri q su $B_D=-0{,}105386491$ i $B_N=-0{,}303138912$. Pozitivna $\Gamma$ ondje je moguća zbog preostalih članova (2). Sirovi zbroj na B najveći je pri 0 na cijelom zapisu i pri p na samom silasku. Na A najveći je pri q tijekom silaska i pri r u cijelom zapisu.

**Kasnije pokriće.** Na B se pri q dobiva $\Gamma=+0{,}03659945$, a pri r $-0{,}02641160$. Za koeficijent c točan pozitivni višak u q među izmjerenim vrijednostima iznosi $[0{,}03659945-c\,1{,}311796966\cdot10^{-6}]_+$. Dodatni pad cilja između lokalnog vrha pri 7,124392 i r iznosi približno 0,067772. Promjena predznaka prema minusu je između uzoraka 9,58868 i 9,63109. Na A nema takvog kasnijeg pokrića do r. Pozitivan broj prije oduzimanja desne strane sam po sebi nije kršenje (G).

**Koji rez maksimizira lijevo minus desno?** Na $[p,q]$ na obje putanje to je dno q za svaki $c\ge0$, jer je desna strana konstantna ondje. Na $[p,r]$ to je r za A, a 7,124392 za B. Na cijelom skupu glavnih uzoraka, uključujući raniji manji pad, najveća razlika na A je
$$
 \max\{0{,}02006055-10^{-6}c,\quad
       0{,}27975193-1{,}311796966\cdot10^{-6}c\}.
$$
Režu se pri $c\simeq832886$. Za manji c najteži je rez pri r, za veći c pri 0,475273. Na B najveća je razlika $0{,}04189980-10^{-6}c$ pri 0,411621 za sve $c\ge0$. [Provjera](report.py) uspoređuje svaku afinu funkciju u nuli i na pozitivnom sjecištu te provjerava minimalnu kosinu troška za završni polupravac. Najveći uzorkovani $\Gamma/b_*$ je oko 213259 na A i 41899,8 na B. Ovo nisu konstante za $\mathbb R^3$.

### Što je ostalo nakon plaćenih izdvajanja

Za zasebnu provjeru (7) uzeli smo dijagnostički $\kappa=5\cdot10^7$, $K_3=1$ na obje periodičke putanje. Oni ne ulaze u $\Gamma$, $B_D$ ili $B_N$. U svakom čvoru računa dovoljan je gornji test
$$
 \Phi\le w L_0\log(1+g_{\max}/(b+C)),\qquad
 L_0=\int_{g>C}\sigma_+/(\nu^2\dot\tau).
$$
Doista $m_0\le L_0$ i $h_0\le g_{\max}L_0$ u (3) starog izvoda. Za $\Psi$ još se dodaje $\kappa\theta\,((\log y)')_+/\dot\tau$ kao gornja ocjena, uz provjeru $w\xi S_C/(\nu^2\theta)<\kappa$. U čvorovima je $y\Psi_D,y\Psi<1$ i $\Pi=\mathcal A_+$. Zato pozitivni dijelovi na suženim maskama nisu bili aktivni na tim uzorcima. Nije pretpostavljeno da je $K_3=1$ ili odabrani $\kappa$ dovoljan na proizvoljnom polju. Na primjer, pri q na A su $S_D=-0{,}00057633$ i $S_N=-1{,}17030389$. Sadržani su svi negativni članovi i odvojeno spremljeni pozitivni izdvojeni troškovi. Mali preostali zbroj u (3) ne smije se poistovjetiti s malom lijevom stranom (G).

Na ovim uzorcima nema pozitivne mase za dodatno uklanjanje na razinama u (J). Najveći $S_N+S_D$ u cijelom zapisu je 0 pri 0. Ako se gleda **otvoreni drugi redak (J)** s oduzetom pohranom i $P_m$, na glavnom silasku njegov je najveći uzorak na A −1,269264 pri 6,195410, a na B −1,740056 pri 6,131388. U cijelom zapisu odgovarajući maksimumi su −0,287093 pri 0,425815 i −0,591658 pri 0,411621. Ove vrijednosti ovise o izboru izdvajanja. Nema mjerenja najtežeg reza nepoznate singularne putanje na $\mathbb R^3$.

### Kontrole i ponavljanje

Za svako polje koristimo šest računa istih početnih podataka. N je broj čvorova po smjeru, m poluširina Fourierova reza za $f_k$, a koraci označuju broj jednakih vremenskih podintervala na svakom od sedam glatkih dijelova. Glatki dijelovi razdvojeni su okretima Z, povratkom na rekord i promjenama grane C. Integracija je panelna Simpsonova uz odgovarajuću jednostranu stopu kod prijelaza. Spremaju se krajevi potpunih panela. Periodički pomak je 0,19 ćelija u oba smjera osim za shift, gdje je 0,63. Između čvorova nije certificiran supremum.

| Oznaka | N | m | Koraci | A na dnu | B na dnu | B vrh na zadnjem povratku |
|---|---:|---:|---:|---:|---:|---:|
| low | 160 | 48 | 100 | 0,22843286 | 0,03656456 | 0,04132167 |
| mid | 256 | 64 | 160 | 0,22847719 | 0,03663812 | 0,04139801 |
| fine | 384 | 80 | 240 | 0,22847568 | 0,03659945 | 0,04136007 |
| shift | 384 | 80 | 240 | 0,22845100 | 0,03663370 | 0,04139219 |
| space | 512 | 80 | 240 | 0,22846852 | 0,03661020 | 0,04137046 |
| time | 384 | 80 | 120 | 0,22847578 | 0,03660935 | 0,04136944 |

Raspon $\Gamma(q)$ je $4{,}43\cdot10^{-5}$ za A i $7{,}36\cdot10^{-5}$ za B. Raspon sirovog zbroja na dnu je $4{,}57\cdot10^{-4}$ i $1{,}06\cdot10^{-3}$. Za vrh B nakon dna raspon vremena je 7,120034 do 7,128751, a vrijednosti $7{,}63\cdot10^{-5}$ po širini. Na zajedničkim uzorcima fine prema space, shift, time najveće razlike za $\Gamma$ su redom $1{,}28\cdot10^{-5}$, $4{,}29\cdot10^{-5}$, $8{,}61\cdot10^{-7}$ na A i $2{,}59\cdot10^{-5}$, $5{,}18\cdot10^{-5}$, $2{,}19\cdot10^{-5}$ na B. Vrijednosti su dijagnostičke, bez rigorozne kvadraturne certifikacije. Izvorni [strogi prostorni uvjet N320/N352](../FROZEN_TAIL_PAIRING_PILOT.md) ostaje zasebno otvoren.

U glavnom računu maksimalna apsolutna odstupanja od $\Gamma$ za (2) iz C, iz K s rubom i iz (5) su $1{,}36\cdot10^{-4},3{,}07\cdot10^{-5},7{,}74\cdot10^{-5}$ za A te $5{,}53\cdot10^{-4},1{,}60\cdot10^{-4},2{,}37\cdot10^{-4}$ za B. Promjena maski posebno utječe na radijalnu razliku. Zato je za $\Gamma$ primaran izravan test na F s punim izvorom. Neovisna provjera (3) zadržava i kvadraturni defekt integrala korekcije po $N_T$ koji egzaktno iščezava.

[Račun putanje](sweep.py) koristi DOP853 i [C++ prostorne sredine](quadrature.cpp). Ponavljanje uz Python, NumPy, SciPy, Matplotlib i g++ iz ove mape

~~~bash
export OPENBLAS_NUM_THREADS=1
python -B sweep.py
python -B report.py
python -B plot.py
~~~

Posljednje dvije naredbe mogu se izvršiti i bez prve iz priloženih komprimiranih CSV-ova. Datoteke low, mid, fine, shift, space i time s nastavkom csv.gz sadrže sve pojedinosti. U drugom računu svaka kontrola ponovno računa vlastiti rekord. Nije preuzet budući rekord za raniji rez.

| Stupci u CSV-u | Sadržaj |
|---|---|
| case, lane, T, X, y, D_start, D_end | Putanja, kontrola, rez, stanje i krajevi $D_T$ u tim primjerima. Jednaki krajevi označavaju prazan skup do nul-skupa. |
| D_G, N_A, raw_sum | $B_D,B_N$ i njihov sirovi zbroj iz (2) |
| D_remaining, N_remaining, remaining_sum | $S_D,S_N$ i njihov zbroj nakon izdvajanja iz (3) |
| open_remainder, paid_total | $S_D+S_N-\mathcal B(H)-P_m$, odnosno $P(T)$ |
| D_target, N_target, target | $\Gamma_D,\Gamma_N,\Gamma$ iz izravnog testa na F |
| rhs_without_C, required_C | $b_*(T)$ i potpisani omjer $\Gamma/b_*$ |
| J_xi, N_Pi, D_paid | Zadnji pomak praga, integral $\Pi$ na $N_T$, izdvojeni pozitivni doprinos na $D_T$ |
| H_initial, B_H, P_m, terminal_edge, I_R | Početni H, $\mathcal B(H)$, $P_m$, $w\Delta E$ i integral izravnog viška |
| defect_C, defect_K, defect_cost | Izravni cilj minus tri rekonstrukcije |
| int_AG, int_mixed, int_turn, int_diff, int_rho | Kumulativni članovi $\mathcal G$ na cijelom prefiksu u proširenim tablicama |
