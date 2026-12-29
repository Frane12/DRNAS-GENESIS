# Potpisani integral iz (8)–(9) na rekordima

[Izvorni integral](../ANALYSIS.md) · [CORE provjera](CORE.md) · [Izvršivi testovi](check.py) · [Rezultati](checks.json)

**Doseg rezultata.** Dobivamo izravnu dvostranu procjenu za izvorni $I$ na $\mathbb R^3$. U potpisanom ostatku tlak i deformacija djeluju samo kroz parove prostornih amplituda iznad praga koji na neograničenim rekordima teži u beskonačnost. Miješani viskozni rad ima svoj lokalni prag. Na kraju se uklanja mali pozitivni dio **ukupne** stope, uz očuvanje negativnog dijela te stope. Pogreška nema vodeći koeficijent na ciljnoj skali. Preostala pozitivna masa još nije ograđena nakon kompenzacije. Univerzalna gornja ograda i globalna regularnost ostaju otvorene.

Osnova je revizija [9bc98fc](https://github.com/Frane12/DRNAS-GENESIS/commit/9bc98fc67a648b903e2cf5e00c2665a493f2491b). Slijedimo upravo [kombinirani prag, (1)–(9)](../ANALYSIS.md), uključujući tamošnji **donji** prag C. U [novijoj bilanci](../../signed_tail/net/README.md) C, korekcija, maske i cilj $\Gamma$ su drukčiji. Ovdje ne mijenjamo $I$ u $\Gamma$ i ne prenosimo procjenu s jedne maske na drugu.

## 1. Što se može izravno upotrijebiti na kraju rekorda

Radimo na glatkim prefiksima jednog neforsiranog rješenja do fiksnog konačnog horizonta, s pretpostavkama [rekordnog teorema](../../record_price/README.md). Netrivijalni slučaj ima $U=\|u\|_2^2>0$, $Z=\|\nabla u\|_2^2>0$. Neka su $M=\max_{s\le t}Z$, $X=M/Z_0$, $y=Z/Z_0$, $L=1+\log X$, $w=1/L$, $\Lambda=\log L$, $h=1+\Lambda$. Izvorni pragovi glase
$$
 F=b_1X^{2/5}(1+y)+b_2(1+y)^{5/4}(U_0/U)^{1/4},
 \qquad C=b_1 X^{2/5}+b_2(U_0/U)^{1/4}.
$$
Pišemo $A=\nabla u$, $G=Au$, $g=|G|$, $e=G/g$ na pozitivnom skupu, $P=\langle\Delta u,G\rangle$, $A_2=\|\Delta u\|_2^2$. Neka su $D_C=D_{r,C}+D_{a,C}$, $d_F=D_{r,F}+D_{a,F}/4$ i $v_C=C'\int(g-C)_+/(b+C)\ge0$. Na skupu $\mathcal O$ iz (9) računamo **istu** stopu
$$
 \mathcal K=w(q_C-D_C+d_F-v_C)+\gamma(P-\nu A_2),\qquad
 \gamma=\frac{2\lambda\nu^2}{Z}\,1_{Z<M}\theta,\qquad
 I(t)=\int_{[0,t]\cap\mathcal O}\mathcal K\,ds.                    \tag{10}
$$
Naime $Z'=2(P-\nu A_2)$, pa je zadnji član $-\nu^2\mathcal S'$ iz (7). Ostaje i pri stvarnom povratku. Nema dijeljenja razlikom $P-\nu A_2$.

Na cijelom prefiksu uvedimo neopadajući bezdimenzijski iznos
$$
 n(t)=\nu^{-2}\left[
 \int_0^t w d_F\,ds-\int_0^t E_C\,dw+
 \int_{[0,t]\setminus\mathcal O}\mathcal K_-\,ds\right],
 \qquad \mathcal K_-=\max(-\mathcal K,0).
$$
Iz $\mathcal K=w(E_C'+d_F)-\nu^2\mathcal S'$ dobivamo bez rezanja derivacije maske
$$
 I(t)=w(t)E_C(t)+\nu^2 n(t)-E_C(0)-\nu^2\mathcal S(t)
                -\int_{[0,t]\setminus\mathcal O}\mathcal K_+\,ds.   \tag{11}
$$
Po dokazu za izostavljene sektore prije prve nejednakosti u (9) posljednji integral je ograničen s $C_{\rm data,T}$. Za to se koristi nepozitivnost pri velikom a i integrabilna majoranta $C Z$ na ostalom izostavljenom skupu. Dakle na svakom rekordnom završetku za fiksni $K_0$ vrijedi
$$
 0\le \int_{[0,t]\cap\mathcal O} w d_F\,ds
 \le \nu^2 n(t)\le I(t)+K_0.                                      \tag{12}
$$
Ovo je usporedba s veličinom koju želimo procijeniti. Nije pretpostavka da je $n$ mali. Na presjeku ispod rekorda desno treba dodati $\nu^2\mathcal S(t)$. Početni član i memorija u (11) uključeni su jednom.

## 2. Uzročni prag i integrabilna cijena

Stavimo $V_*=\nu\sqrt{Z_0/U_0}$ i izaberimo prag B s jedinicom korijena brzine,
$$
 B^2=V_*\sqrt{U_0/U}\,(h+n)
       +\frac{w d_F}{Z\sqrt{1+n}},\qquad
 J_B(t)=\int_0^t B^2 Z\,ds .                                      \tag{13}
$$
Sve veličine u B su trenutačne ili prošle. Prag se upotrebljava tek u prostornoj kontrakciji. Ne zamjenjuje C ili F u deriviranoj entropiji. Točno vrijedi
$$
 \int_0^t Z\sqrt{U_0/U}\,ds
 =\frac{\sqrt{U_0}}{\nu}(\sqrt{U_0}-\sqrt{U(t)}),\qquad
 \int_0^t\frac{w d_F}{\sqrt{1+n}}\,ds
 \le 2\nu^2(\sqrt{1+n(t)}-1).
$$
Prvo je kinetička jednakost. Drugo slijedi iz definicije n. Ako $X\to\infty$ u konačnom vremenu, dijeljenjem prvog ponderiranog integrala u (13) s $h(t)+n(t)$ dobivamo nulu u limesu. Doista, za fiksni s omjer $(h(s)+n(s))/(h(t)+n(t))$ teži nuli, a na prefiksu je najviše jedan. Stoga
$$
 J_B(t)=o\!\left(\nu^2(h(t)+n(t))\right).                          \tag{14}
$$
Prag se može množiti bilo kojim unaprijed fiksiranim pozitivnim faktorom. Nijedan od ovih koraka ne pretpostavlja pozitivnu donju ogradu U na budućem intervalu.

## 3. Zajednička kontrakcija u entropijskoj metrici

Neka su $\Pi_r=ee^\top$, $\Pi_a=1-\Pi_r$, a za $f=C,F$
$$
 l_f=\left[\log\frac{g+b}{f+b}\right]_+,\quad
 \omega_{f,r}=\frac{1_{g>f}}{g+b},\quad \omega_{f,a}=\frac{l_f}{g},\quad
 W_f=\omega_{f,r}\Pi_r+\omega_{f,a}\Pi_a .
$$
Na nulama uzimamo nulu za oba testa. Matrice djeluju slijeva na stupce. Definiramo samoadjungirane kontrakcije J i D na aktivnom skupu preko
$$
 J^2=\frac{\omega_{F,r}}{\omega_{C,r}}\Pi_r+
       \frac{\omega_{F,a}}{4\omega_{C,a}}\Pi_a,\qquad D^2=1-J^2 ,
$$
s omjerom $0/0=0$ i nenegativnim korijenima. Ovdje J označava operator, a $J_F$ raniji integral. Uz Lerayevu projekciju $\mathbb P$ i $\mathbb Q=1-\mathbb P$ stavimo
$$
 \begin{aligned}
 Y&=\sqrt{w\nu}\,W_C^{1/2}\nabla G,\\
 X_p&=\sqrt{w/\nu}\,W_C^{1/2}
        (-\mathbb QG\otimes u+u\otimes\mathbb P G),\\
 X_v&=2\sqrt{w\nu}\,W_C^{1/2}AA^\top .
 \end{aligned}
$$
Budući da je $\nabla p=-\mathbb QG$, $Y:(X_p+X_v)$ integrira u $wq_C$. Imamo
$$
 \|Y\|_2^2=wD_C,\qquad \|JY\|_2^2=w d_F,\qquad
 \|DY\|_2^2=w(D_C-d_F).
$$
Time se (10) zapisuje s jednim negativnim kvadratom $-\|DY\|_2^2$. Točno ostaju puni radijalni gubitak na $C<g\le F$ i kutni gubitak $D_{a,C}-D_{a,F}/4$. Nema trošenja fizičkog $3D_3/4$.

## 4. Donor i primatelj pod istim pragom kroz Lerayevu projekciju

Definirajmo
$$
 N=\sqrt{|A|^2+(Z/U)|u|^2},\qquad s=g/N,\qquad
 t_j=\sqrt{w\omega_{C,j}/\nu}\,|u|,\quad j=r,a .
$$
Ovdje je $s$ prostorna amplituda pri fiksnom vremenu. Omjere na nulama uzimamo kao nulu. Tada $\|N\|_2^2=2Z$, $s\le\min(|u|,\sqrt{U/Z}|A|)$. Za $f=Ne$ na $g>0$ i nulu drugdje vrijedi $G=sf$. Operator
$$
 \mathcal T f=-\mathbb Q f\otimes\widehat u+
                     \widehat u\otimes\mathbb P f,\qquad
 \widehat u=u/|u|
$$
s nulom za $\widehat u$ gdje $u=0$, ima normu najviše $\sqrt2$ iz $L^2$ u matrični $L^2$ po ortogonalnosti projekcija. Uz $T=\sum_j t_j\Pi_j$ vrijedi $X_p=T\mathcal T(sf)$.

Želimo izbaciti male umnoške $t_j(x)s(z)$ **preko** nelokalnog operatora, s odvojenim točkama primatelja x i donora z. Postavimo $s_0=V_*$, $t_0=B/s_0$, $\alpha_j=t_j/t_0$, $\beta=s/s_0$. Sljedeći realan tenzor definiran je integralom u $L^2$,
$$
 L_p=B\int_{\mathbb R}
  \left(\sum_j\alpha_j^{i\xi}\Pi_j\right)\mathcal T(\beta^{i\xi} f)
        \frac{d\xi}{\pi(1+\xi^2)}.                                 \tag{15}
$$
Na nuli se potencija postavlja na nulu. Oba kompleksna množitelja imaju normu najviše jedan. Simetrija u $\xi$ vraća realan rezultat. Zato
$$
 \|L_p\|_2\le\sqrt2 B\|f\|_2\le2 B\sqrt Z .
$$
Za jednostavne amplitude pozitivnih vrijednosti na pojedinom paru blokova množitelj u (15) iznosi
$$
 B e^{-|\log z_*|},\qquad z_*=\frac{t_j(x)s(z)}B .
$$
Ovo je Fourierov integral Cauchyjeve gustoće. Izvorni faktor bio je $Bz_*$. U $H_p=X_p-L_p$ na tom paru ostaje samo
$$
 \boxed{B\,(z_*-z_*^{-1})\,1_{z_*>1}}.                             \tag{16}
$$
Na nuli je rezultat nula. Precizno značenje za opće amplitude je konvergencija blokovskih aproksimacija u $L^2$. Posebno je doprinos iz skupa $s\le S$ na kanal $t_j\le B/S$ točno nula za svaki $S>0$. [CORE](CORE.md) daje dokaz bez apsolutnog integriranja singularne jezgre i alternativnu realnu faktorizaciju. Oštro rezanje kernelom $1_{z_*\le1}$ ne koristi se.

Za miješanu viskoznost uzmimo lokalno
$$
 L_v=X_v\min(1,BN/|X_v|),\qquad H_v=X_v-L_v
$$
s nulom na nulama. Neka su $L_0=L_p+L_v$, $H=H_p+H_v$. Vrijedi
$$
 \|L_0\|_2\le c_0 B\sqrt Z,\quad c_0=2+\sqrt2,\qquad
 H_v\ne0\ \Longrightarrow\
 2\sqrt{w\nu\max_j\omega_{C,j}}\,|A|> B .
$$
Druga tvrdnja slijedi iz $|AA^\top|\le |A|^2\le N |A|$. Za $H_p$ su nužni parovi s
$$
 |u(x)|\min\!\big(|u(z)|,\sqrt{U/Z}|A(z)|\big)
       > B\sqrt{\nu/(w\omega_{C,j}(x))}.
$$
Na neaktivnom kanalu nema takvih parova. Ovo su uvjeti potpore, bez tvrdnje da im je rad pozitivan.

## 5. Izravna potpisana ocjena i prijenos istog koeficijenta

Dovršimo kvadrat **samo u već oduzetom dijelu**. Najprije prostorno zbrojimo
$$
 \mathcal R=
 \langle Y,H\rangle-\|D(Y-L_0/2)\|_2^2
       -w v_C+\gamma(P-\nu A_2).
$$
Zatim računamo
$$
 m=\min(\mathcal R_+,B^2 Z),\qquad
 R=\mathcal R-m=(\mathcal R-B^2 Z)_+-\mathcal R_-,
 \qquad I_H(t)=\int_{[0,t]\cap\mathcal O} R\,ds.                    \tag{17}
$$
Ovo je novi m, bez dodatnog oduzimanja iz drugih radova. Na svakom presjeku vremena vrijedi
$$
 \mathcal K=R+m+\tfrac14\|D L_0\|_2^2+\langle JY,J L_0\rangle .
                                                                    \tag{18}
$$
Koristili smo $J^2+D^2=1$. Zamjena $\|D(Y-L_0/2)\|_2^2$ s $\|DY\|_2^2$ bez miješanog člana nema opravdanja. Takva pogreška mogla bi ovisiti o nekontroliranom $D_C-d_F$.

Cauchy samo u zadnjem članu (18), najprije u prostoru pa u vremenu, daje na **svakom prefiksu**
$$
 \boxed{
 |I-I_H|\le (1+c_0^2/4)J_B+c_0\sqrt{J_B\,\nu^2 n(t)} .
 }                                                                  \tag{19}
$$
Na rekordima iz (12)–(14) slijedi $|I-I_H|=o(\nu^2 h+I+K_0)$. Stoga je na **svakom** nizu neograničenih rekordnih završetaka
$$
 \limsup\frac{I}{\nu^2\Lambda}
 =\limsup\frac{I_H}{\nu^2\Lambda},\qquad
 \liminf\frac{I}{\nu^2\Lambda}
 =\liminf\frac{I_H}{\nu^2\Lambda}.                                  \tag{20}
$$
Za provjeru uzeti omjer $(\nu^2 h+K_0+I_H)/(\nu^2 h+K_0+I)$, koji teži jedan. Obje tvrdnje vrijede i za beskonačne limese. Nismo pretpostavili ograničenost nijednog normaliziranog integrala.

### Koji potpisani dio još može prijeći cijenu

Neka je $0<c<c_\eta$ za isti $\eta$ i isti radijalni koeficijent kao u [donjoj ogradi](../../JOINT_INTERBAND_MATERIAL_HEAT_TAIL_CLOSURE.md). Stavimo $\ell=\log X$. Na svim dovoljno kasnim rastućim rekordima vrijedi $\mathcal O$, kako je provjereno u [CORE](CORE.md). Zato je
$$
 I_H-c\nu^2\Lambda
 =\int_{[0,t]\cap\mathcal O}
 \left[(\mathcal R-B^2 Z)_+-\mathcal R_- -c\nu^2w\ell'\right]ds
 +O_{\rm data,T}(1).                                                \tag{21}
$$
Dovoljno je dokazati da desna strana podijeljena s $\nu^2\Lambda$ ima liminf najviše nula po rekordima za neki takav c. Po (20) to bi dalo upravo traženi strogi limsup na podnizu. Negativni dio $\mathcal R_-$ ulazi u cijelosti i samo jednom.

U (21) pozitivan doprinos u danom trenutku traži
$$
 \langle Y,H\rangle+\gamma(P-\nu A_2)>
 B^2Z+\|D(Y-L_0/2)\|_2^2+w v_C+c\nu^2w\ell' .                     \tag{22}
$$
Na silasku korekcija smanjuje višak, na rastućem rekordu nestaje, a na oporavku ispod rekorda može sama stvoriti višak. Posebno ako je $\gamma(P-\nu A_2)\le B^2Z/2$, mora ostati više od $B^2Z/2$ rada kroz (16) ili miješani dio, zajedno i nakon kvadrata. Nema singularne procjene pri $P=\nu A_2$.

Preostalu mogućnost velikog povratnog člana možemo također prostorno ograničiti. Za $\gamma>0$ imamo identitet
$$
 \gamma(P-\nu A_2)=
 \frac{\gamma}{4\nu}\|\mathbb P G\|_2^2
 -\gamma\nu\left\|\Delta u-\frac{\mathbb P G}{2\nu}\right\|_2^2 .
$$
Ako je to više od $B^2Z/2$, onda $\|G\|_2^2>2\nu B^2 Z/\gamma$. Na $s\le B\sqrt{\nu/(2\gamma)}$ integral funkcije $g^2=s^2N^2$ iznosi najviše $\nu B^2 Z/\gamma$. Nužno je stoga
$$
 \boxed{\int_{s>B\sqrt{\nu/(2\gamma)}}g^2>
                  \frac{\nu B^2Z}{\gamma}.}                       \tag{23}
$$
Ne dodajemo kvadrat iz ovog testa u (17). Tako je za svaki pozitivan neto doprinos u (21) nužan barem jedan od dva događaja. Ili jaka zajednička kontrakcija kroz prostorne pragove iz §4 nadvlada reakciju ili na oporavku postoji koncentracija iz (23). Nema zaključka da svaki od tih događaja daje pozitivan doprinos.

**Otvoreno.** Procjena (19) kontrolira sve uklonjene članove na potrebnoj relativnoj skali. Preostaje kompenzacija (21) na stvarnoj putanji. Za velike umnoške u (16) množitelj raste kao $z_*$. Nastavak dokaza iz (15) na taj dio tražio bi uniformnu ogradu rastućeg množitelja integralom faza s konačnom ukupnom varijacijom, što je nemoguće čak na jednom skalarnom bloku. Ni kvadrat u (22) ne kontrolira radijalni smjer na $g>F$, gdje je $D\Pi_r=0$. Odvojeno odbacivanje povratne korekcije također bi promijenilo I. Ovo identificira gubitak za ovu metodu, bez protudokaza mogućnosti druge kompenzacije u 3DNS. Jača [nužna divergencija](../../record_price/SIGNED.md) i (9), (20) znače da bi se na hipotetskoj singularnoj grani i $I_H/(\nu^2\Lambda)$ morao povećati do $+\infty$. To je uvjetna donja ograda. Globalna regularnost nije dokazana.
