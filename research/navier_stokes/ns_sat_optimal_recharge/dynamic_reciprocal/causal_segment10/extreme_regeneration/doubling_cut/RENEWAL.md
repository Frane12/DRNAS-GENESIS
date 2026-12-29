# GENESIS • obnova u brzom udvostručenju

[Oznake, polazište i isti rez](CORE.md) · [Dugi boravci](BALANCE.md)

## 1. Završni test i zabrana ponovnog knjiženja

U projektu [raniji izvod, §2](../../RECORD_DOUBLING_CAUSAL_FRESH_BAND_NECESSITY.md) razdvaja stari i novi gradijent u pojasu. [Test adjungiranom toplinom](../../CAUSAL_ORTHOGONAL_ADJOINT_COMPOSITE_EXACT_GATE.md) koristi obnovljeni vektor, a [test terminalne faze, §2](../../CORE_CAUSAL_TERMINAL_PHASE_SELECTOR_AND_TRANSITION_SCALING.md) prikazuje projekciju od proizvoljnog međuvremena. To su bliski prethodnici. Ovdje prvo izvodimo traženu verziju s **cijelim završnim poljem** i normalizacijom $\sqrt{Z(b)}$.

Neka su $a_j=t_j$, $b=t_{j+1}$, $H_s=e^{\nu s\Delta}$ za $s\ge0$, $N=-\mathbb P G$, $L=-\Delta$. Na svakoj dovršenoj etapi imamo
$$
 u(b)=o_j+f_j,\qquad
 o_j=H_{b-a_j}u(a_j),\qquad f_j=\int_{a_j}^b H_{b-s}N(s)\,ds.
$$
S $\phi_j(s)=H_{b-s}Lu(b)/\sqrt{Z(b)}$ dobivamo
$$
 \int_{a_j}^b\langle N,\phi_j\rangle ds
 =\frac{\langle\nabla f_j,\nabla u(b)\rangle}{\sqrt{Z(b)}}
 =\sqrt{2Z_j}-\frac{\langle\nabla o_j,\nabla u(b)\rangle}{\sqrt{2Z_j}}
 \ge(\sqrt2-1)\sqrt{Z_j}.                                        \tag{6}
$$
Neovisno, $\frac{d}{ds}\langle u(s),\phi_j(s)\rangle=\langle N,\phi_j\rangle$ jer se poništavaju dva toplinska člana. Kvadrat norme daje $2Z_j=\|\nabla o_j\|_2^2+2\langle\nabla o_j,\nabla f_j\rangle+\|\nabla f_j\|_2^2$. Ulaz u (6) sadrži jedan miješani član i jednu novu normu na kvadrat, podijeljene s $\sqrt{2Z_j}$. Nije opravdano zamijeniti ulaz samo novom normom.

Za $i<j$ je $H_{t_{j+1}-t_{i+1}} f_i$ dio $o_j$. Kad bi se svaki završni test počinjao u nuli, isti raniji N ulazio bi u sve kasnije testove. Na izvornim disjunktnim etapama svaki s je u jednom unutarnjem integralu. Čak i pri razlaganju naslijeđenog polja vrijedi
$$
 \frac{\|\nabla H_{t_{j+1}-t_{i+1}}f_i\|_2}{\sqrt{Z_j}}
 \le(1+\sqrt2)\,2^{-(j-i)/2}.
$$
Ukupna apsolutna izravna projekcija **jednog** $f_i$ na kasnije normalizirane testove (6) podijeljene sa $\sqrt{Z_j}$ stoga je ograničena geometrijskim redom. To samo po sebi ne sprječava stvaranje novih $f_i$ putem nelinearnosti.

## 2. Nužan pozitivan unos u lokalnom pojasu unutar brze etape

**Tvrdnja.** Postoje $0<\alpha<1<\beta$, $h>0$, $c>0$ ovisni o fiksnom K i konstantama zaglađivanja tako da za svaku dovoljno kasnu brzu etapu postoji prozor $[s_j,b_j']\subset I_j\cap\mathcal R$ duljine $h/(\nu k_j^2)$, $k_j=Z_j/\nu^2$. Za ortogonalni Fourierov projektor $Q_j$ na $\alpha k_j\le|\xi|\le\beta k_j$ vrijedi
$$
 \begin{split}
 \inf_{s\in[s_j,b_j']}\|\nabla Q_j u(s)\|_2^2&\ge c Z_j,\\
 \mathcal W_j=\frac1{Z_j}
 \int_{s_j}^{(s_j+b_j')/2}
 \langle N(s),H_{b_j'-s} L Q_j u(b_j')\rangle\,ds&\ge c .
 \end{split}                                                       \tag{7}
$$
U (7) koristi se drugi, unutarnji završetak. Nije pretpostavljeno da je $t_{j+1}$ trenutak velike proizvodnje. (6) i (7) nisu dva doprinosa koja se smiju zbrojiti.

**Dokaz.** Koristimo jedinice $y=k_j x$, $\sigma=\nu k_j^2(t-t_j)$, $u=\nu k_j v$. Tada je $\|\nabla v\|_2^2=Z/Z_j\le2$ kroz svu dostupnu prošlost do $t_{j+1}$. Unutar etape je $d\tau=(Z/Z_j)^2d\sigma$, pa se ta dva sata ne identificiraju. Na dovoljno kasnim etapama za svaki fiksan konačan korak u prošlost imamo uniformne ograde za $\|\nabla^m v\|_2$ ($m\ge1$), $\|v\|_\infty$ i prostorne derivacije u supremumu. To slijedi restartom [Fourierove ocjene](../record_price/README.md#uniform-analytic-radius-in-record-units) s početnom normom najviše $\sqrt2$, uz kraće fiksno vrijeme. Nije potrebna uniformna norma $\|v\|_2$. Iz $v_\sigma=\Delta v-\mathbb P(v\cdot\nabla v)$ i Leibnizova pravila slijede i uniformne ograde za $\|v_\sigma\|_{H^2}$ te $\|\partial_\sigma(v\cdot\nabla v)\|_2$. Sve vrijedi do samog kraja etape, bez korištenja sljedećeg rekorda.

Iz (2) uzmimo rastući rekord $s_j$ u srednjih šest osmina raspona $\ell$ gdje je $d\ge\delta$. U skaliranim jedinicama $P_v-\|\Delta v\|_2^2=(Z/Z_j)^3 d\ge\delta$. Preostala osmina $\log 2$ do kraja i $d\ell/d\sigma\le8D_*$ daju mjesta za fiksan desni interval. Zbog uniformne derivacije, uz dovoljno mali $h=h(K)>0$ razlika ostaje barem $\delta/2$, pa je cijeli prozor rastući rekord.

Pišimo $N_v=-\mathbb P(v\cdot\nabla v)$ i Q za skalirani pojas. Izvan pojasa vrijedi
$$
 |\langle N_v,L(1-Q)v\rangle|
 \le \alpha\|N_v\|_2\|\nabla v\|_2+
       \beta^{-1}\|\nabla N_v\|_2\|\Delta v\|_2 .
$$
Odaberimo rubove da je desno najviše $\delta/8$. Time je $\langle N_v,LQv\rangle\ge3\delta/8$, što uz $\|LQv\|\le\beta\|\nabla Qv\|$ daje prvu tvrdnju. Nadalje
$$
 \|e^{(\sigma_b-\sigma)\Delta}LQv(\sigma_b)-LQv(\sigma)\|_2
 \le h\left(\sup\|Lv_\sigma\|_2+\sup\|L^2v\|_2\right).
$$
Smanjimo h još jednom da pogreška u sparivanju bude najviše $\delta/8$. Sada je integrand u skaliranim jedinicama barem $\delta/4$ na prvoj polovici. Vraćanje jedinica daje drugi redak (7) s donjom ogradom $h\delta/8$. Izbor prvog trenutka može se napraviti na kompaktnom dijelu rekordnih razina s uvjetom $d\ge\delta$.

## 3. Koliko star može biti stvarni donor

U istim jedinicama izaberimo širi pojas $Q^+$ s rubovima $\alpha_+,\beta_+$ i stavimo $v^+=Q^+v$. Za sve testirane trenutke
$$
 \|v-v^+\|_\infty+\|\nabla(v-v^+)\|_3
 \lesssim \alpha_+^{1/2}\|\nabla v\|_2+
             \beta_+^{-1/2}\|\Delta v\|_2 .
$$
Za supremum primijeniti Fourierov Cauchy s težinom $|\xi|$ ispod i $|\xi|^2$ iznad pojasa. Za drugi dio upotrijebiti $\dot H^{1/2}\hookrightarrow L^3$ na gradijentu. Slijedi $\|v\cdot\nabla v-v^+\cdot\nabla v^+\|_2$ proizvoljno malen, jer $\|v^+\|_6$ i $\|\nabla v\|_2$ ostaju omeđeni. Nema pretpostavke lokalnosti tlaka u prostoru.

Za bilo koji od ta dva **fiksna** skalirana pojasa R s rubovima $d_R,D_R$ definirajmo dio stvoren stvarnim donorom na ograničenim toplinskim starostima
$$
 V_R(\sigma)=\int_{\epsilon}^{H}e^{r\Delta}R N_v(\sigma-r)\,dr .
$$
U oba pojasa vrijedi
$$
 \|Rv(\sigma)-V_R(\sigma)\|_{H^2}
 \le C_R(e^{-d_R^2 H}+\epsilon).
$$
Naime, preostalo je $e^{H\Delta}Rv(\sigma-H)$ s $\|Rv\|_2\le d_R^{-1}\|\nabla v\|_2$ i integral duljine $\epsilon$ s omeđenim $\|N_v\|_2$. Izaberimo najprije pojas $Q^+$, zatim konačni H i pozitivni $\epsilon$ dovoljno mali. U (7) oba donora mogu se zamijeniti s $V_{Q^+}$, a završni $Qv$ s $V_Q$, uz očuvanje barem polovice pozitivne donje ograde. To slijedi iz upravo dokazanih uniformnih ocjena i $H^2\hookrightarrow L^\infty$. U unutarnjem $N_v$ još uvijek se uzima puni NS. Izvor se ne zamjenjuje autonomnim razvojem pojasa.

Za raniji doseg $t_{j-m}$ imamo već na $t_j$ minimalnu toplinsku starost u jedinicama j,
$$
 \nu k_j^2(t_j-t_{j-m})\ge(4^m-1)/(4D_*).
$$
Doista, $(Z^{-2})'\ge-4D_*/\nu^3$. Dakle doprinos prenesen **linearnim** toplinskim tokom iz tog dosega u gradijent pojasa R nakon $t_j$, podijeljen sa $\sqrt{Z_j}$, ne prelazi
$$
 \boxed{2^{-m/2}\exp[-d_R^2(4^m-1)/(4D_*)].}                     \tag{8}
$$
Za H iz prethodnog odlomka dovoljan je fiksan broj m prethodnih etapa da obuhvati sve upotrijebljene starosti. Ujedno je svaka frekvencija u najviše $1+\lceil\log_2(\beta_+/\alpha_+)\rceil$ proširenih pojaseva. Time su i vremenska i frekvencijska ponovna upotreba stare linearne komponente ograničene. Ista nelinearna struktura može proizvesti **novi** izvor pri drukčijoj frekvenciji. (8) ne zabranjuje to ponavljanje.

## 4. Neovisna gornja ocjena broja kroz jedan potpisani rad

Za $J=J(T)$ dovršenih etapa, uz iste rubove iz (7), uzmimo **jedan** Fourierov množitelj
$$
 m_J(\xi)=\max_{0\le j<J} k_j 1_{\alpha k_j\le|\xi|\le\beta k_j},
 \qquad M_J=m_J(D).
$$
Prazni maksimum je nula. Ne ovisi o tome koje su etape brze. U svakoj frekvenciji upisuje se samo maksimum. Ovo je test cijelog prefiksa na rezu T s fiksnim množiteljem, bez diferenciranja $J(T)$ ili korištenja budućnosti iza reza.

Na svakom disjunktnom prozoru iz (7),
$$
 \nu\int_{s_j}^{b_j'}\langle Lu,M_Ju\rangle dt
 \ge \nu k_j c Z_j \frac{h}{\nu k_j^2}=ch\nu^2 .
$$
Skalarni produkt stvarne NS jednadžbe s $M_Ju$ kroz **sva** vremena do T stoga daje
$$
 \boxed{ch\nu^2(N_K(T)-J_0)
 \le \frac12\langle u_0,M_Ju_0\rangle-\frac12\langle u(T),M_Ju(T)\rangle
       +\int_0^T\langle-\mathbb P G,M_Ju\rangle dt.}                \tag{9}
$$
$J_0$ pokriva samo konačni početak. Kako je $m_J\le|\xi|/\alpha$, prvi je član najviše $\|u_0\|_{\dot H^{1/2}}^2/(2\alpha)$. Ovo daje gornju ocjenu broja neovisno o $\Gamma$. Desna strana je identična jednom spektralno ponderiranom viskoznom integralu. To nije dodatna alokacija te disipacije u (1) ili u (6).

**Prvi gubitak za broj.** Da bi (9) dalo $N_K(t_J)=O_K(\log(1+J))$, dovoljno je ograničiti zadnja dva člana desno na taj red u jedinicama $\nu^2$. Nema takve ograde iz kinetičke jednakosti. Na primjer, neposredna zamjena $m_J$ najvećom težinom daje najviše $k_{J-1}U_0/2$, a procjena po prozoru običnom kinetičkom cijenom zahtijeva samo $ch\nu^2/k_j$. Red tih zahtjeva konvergira čak i za svaku etapu. Gruba kardinalna ograda ostaje $N_K(t_J)\le J$. Na razini pojedinog prozora nedostaje ograda učestalosti pozitivnog faznog sparivanja u (7) nakon zamjene iz §3. Procjena starog polja ne daje tu ogradu.

## 5. Veza s istim tlakom i cijenom

U punoj jednadžbi $N=-\mathbb P G$, $\nabla p=-\mathbb QG$, $\mathbb Q=1-\mathbb P$. Solenoidalni testovi (6), (7) i (9) ne određuju zasebno $\mathbb QG$. U (1) je naprotiv $T_G=-\mathbb QG\otimes u-u\otimes N+2\nu AA^\top$. Obje projekcije dolaze iz istog G i vraćaju se prije izračuna j. Na prozorima (7) pozitivni $d$ je omeđen odozdo s $\delta/16$ jer $Z/Z_j\le2$. Po kutnoj lemi svaki prozor nosi i barem $c_K\nu^2$ u $\int w d_F$. To je drugi dokaz nužne cijene brze etape. Ne pribraja se (4). Za usporedbu s drugim funkcionalom I vrijedi isključivo (5) s punim komplementom.

Čak i dokaz logaritamskog broja ovih prozora ne bi dao gornju ogradu potpisanog rada na cijelim brzim etapama. U (9) nije skrivena tvrdnja o satovima ili o j na ostatku vremena.
