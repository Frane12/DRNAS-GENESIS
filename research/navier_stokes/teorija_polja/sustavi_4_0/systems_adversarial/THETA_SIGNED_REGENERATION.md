# DOT · Regeneracija visokih trojki na rekordima

**GLOBAL REGULARITY — OPEN.** [Konačni kontratest na ℝ³](THETA_FINITE_COHERENT_PREFIX.md) · [NEMESIS i reziduali](theta/README.md) · [registar](CANONICAL_CLASS_SUBCLASS_REGISTRY.md)

**PROVED** ovdje znači da je dan analitički izvod na glatkom prefiksu. Nije oznaka formalne verifikacije ili vanjskog audita. Glavni novi neovisni gornji test u §5 ograničava ostatak na konačan frekvencijski pojas ovisan o rekordu. Ne dokazuje potreban manjak u tom pojasu. Ni u jednom računu nema korištenja ¾D₃.

## 1. CORE · prvi dosezi i fiksni rez

Neforsirani solenoidalni glatki tok na $\mathbb R^3$, $\nu>0$, dovoljno regularnosti i propadanja za sve operacije, unitarni Fourier. Za grublji početak pomaknuti nulu na regularno vrijeme. Pišemo
$$
 E=\|u\|_2^2/2,\quad Z=\|\nabla u\|_2^2/2=\|\omega\|_2^2/2,\quad E'=-2\nu Z,\quad
 Y=Z'=P-D,\quad P=\int\omega^TS\omega,\quad D=\nu\|\Delta u\|_2^2.
$$
$S=\operatorname{sym}\nabla u$, $Q=P-D$, $J=P+D$. Ako je $Z_0=0$ polje je nula. Inače $R(t)=\max_{[0,t]}Z$, $R_j=2^jZ_0$, $t_j$ prvi doseg, $I_j=[t_j,t_{j+1}]$. Koristimo samo dovršene intervale. Apsolutno kontinuirani maksimum ima $R'=\mathbf1_F Y$ gotovo svuda, $F=\{Z=R,Y>0\}$, jer je izvan kontakta lokalno konstantan, a derivacije se na kontaktu podudaraju gotovo svuda. Na prvom dosegu višeg praga $Y(t_{j+1})\ge0$, uključujući dodir. Pišimo
$$
 b=\log2,\quad d\rho=dR/R,\quad m_j=\int_{F\cap I_j} Z\,dt,\qquad M_j=\int_{I_j}Z\,dt .
$$
Ovo razlikovanje je važno u odnosu na [raniji rad](MIDDLE_CORE_HIGH_SELF_RECORD_HELICAL_GRAM_GATE.md) gdje je oznaka $m_j$ korištena za $M_j$. Vrijedi $0<m_j\le M_j$ i $\sum M_j\le E_0/(2\nu)$.

Za $v=P_{>K}u$, $\ell=u-v$ provjera neovisno o vremenskoj ogradi ide preko
$P(u)=-\int\partial_i u_a\,\partial_a u_c\,\partial_i u_c$ iz integracije po dijelovima. Razlika dvaju kubika ima tri teleskopska mjesta s $\nabla\ell$. Svako je najviše $2Z\|\nabla\ell\|_{\infty,F}$ po modulu (Frobenius). Cauchy daje
$$
 \|\nabla\ell\|_{\infty,F}\le(2\pi)^{-3/2}(4\pi K^5/5)^{1/2}\sqrt{2E_0}
 =c_0 K^{5/2}\sqrt{2E_0},\quad c_0=1/(\pi\sqrt{10}).
$$
Ortogonalnost daje $0\le D(u)-D(v)\le 2\nu K^2 Z$. Dakle za oba predznaka
$$
 |Q(v)-Y|,\ |J(v)-J(u)|\le A_K Z,\qquad
 A_K=6c_0\sqrt{2E_0}K^{5/2}+2\nu K^2,\quad C_j=A_K/R_j. \tag{1}
$$
Integracija na $I_j$ daje $|1-S_j|\le C_j M_j$ za $S_j=R_j^{-1}\int_{I_j}Q(v)$. Sumabilnost vrijedi za $K_j=K_0 2^{2j/5}$. Prošireni raspon sam po sebi daje samo ponderiranu verziju s $1/(j+1)$.

## 2. CORE · jača konstanta i stvarna uloga povijesti

Za $s\in[0,t_j]$ i **isti K** od $s$ do $e=t_{j+1}$, stavimo $w=\max(R_j,R)^{-2}$. Integracija po dijelovima za $q=Q(v)$ daje točno
$$
 \Theta_j(K,s)=\int_s^e w q'\,dt
 =\frac{q(e)}{4R_j^2}-\frac{q(s)}{R_j^2}
   +2\int_{F\cap I_j}\frac{q}{R^2}\,d\rho . \tag{2}
$$
Na svakom izletu težina miruje. Negativni i pozitivni dijelovi tu ulaze kroz stvarnu razliku rubova. Kod promjenjivog reza i integriranja samo običnih derivacija na komadima desno još treba oduzeti $\sum w(t_*)[q]_{t_*}$, a za glatku masku uračunati njezinu derivaciju. Kod nedovršenog intervala desni rub je $q(t)/R(t)^2$ s nepoznatim predznakom za $Y(t)$ i masa $d\rho$ je samo $\log(R(t)/R_j)$.

Po (1) dva ruba stoje najviše $C_j/2+C_j$, a integral najviše
$2A_K\int_{R_j}^{2R_j}dR/R^2=C_j$. Zato
$$
 |\Theta_j(K,s)-\Theta_j(0,s)|\le\tfrac52 C_j. \tag{3}
$$
Za $s=0$ ili $Y(s)\le0$ početni gubitak je najviše $Y(0)_+/R_j^2$. Na fronti
$b=\int Y/Z\,dt\le\sqrt{m_j}\,(\int Y^2/Z^3\,dt)^{1/2}$, pa
$$
 \boxed{\Theta_j(K,s)\ge 2 b^2/m_j-\tfrac52 C_j-Y(0)_+/R_j^2.} \tag{4}
$$
Time je potvrđena i predložena slabija konstanta $3/2+2b$. Za bilo koju od tih dviju konstanti $c$ svi nazivnici su strogo pozitivni i
$$
 \sum_j\frac1{\Theta_j(K,s)+c C_j+Y(0)_+/R_j^2}
 \le\frac{\sum_j m_j}{2b^2}\le\frac{E_0}{4\nu b^2}.
$$
Samo su fronte disjunktne. Povijesti u $\Theta$ smiju se preklapati, njihova se energija nigdje ne zbraja. Za $K\le K_0[2^j(j+1)]^{2/5}$ imamo $C_j=O(j+1)$. Stoga na beskonačnoj putanji za svaki konačan $M>0$ indeksi s $\Theta_j\le M(j+1)$ imaju konačnu harmonijsku sumu. Po (3) optimizacija reza uz isti početak ne mijenja postojanje takve ograde s nekom konstantom. Promjena početka na negativnom $Y(s)$ samo povećava nerezani rezultat u odnosu na izostavljanje početnog člana. Za usporedbu s nulom razlika je $(Y(0)-Y(s))/R_j^2$.

## 3. Puna tangenta i tlak

Pišimo $D_t=\partial_t+u\cdot\nabla$, $W=S\omega$, $T=(u\cdot\nabla)\omega$, $\Omega=\operatorname{skew}\nabla u$. Tada
$$
 D_t\omega=W+\nu\Delta\omega,\qquad D_t S=-S^2-\Omega^2-\nabla^2p+\nu\Delta S,\qquad
 -\Delta p=\operatorname{tr}[(\nabla u)^2].
$$
U $P'$ dva mjesta daju $2\|W\|^2$, srednje vraća $-\|W\|^2$ i $\Omega\omega=0$. Viskozni srednji član iščezava globalno jer
$$
 \int\omega^T\Delta S\,\omega=-\int\Delta u\cdot(\omega\cdot\nabla)\omega
 =\int\operatorname{curl}\omega\cdot[\nabla(|\omega|^2/2)-\omega\times\operatorname{curl}\omega]=0.
$$
Preostali $2\nu\langle\Delta\omega,W\rangle$ poništava se s odgovarajućim dijelom $D'=-2\nu\langle\Delta\omega,W-T+\nu\Delta\omega\rangle$. Slijedi
$$
 J'(u)=\|W\|_2^2-\int\omega^T\nabla^2p\,\omega
 +2\nu\langle\Delta\omega,T\rangle-2\nu^2\|\Delta\omega\|_2^2 . \tag{5}
$$
Transport je točno $-2\nu\int S_{ij}\partial_i\omega\cdot\partial_j\omega$ s uključenim faktorom $2\nu$. To uklanja uniformni drift. Ne smije se primijeniti (5) kao jednadžba zasebnog visokog fluida.

Za $d=P_{>K}[-(u\cdot\nabla)u-\nabla p+\nu\Delta u]$ imamo
$$
 Q'(v)=2\langle\operatorname{curl}d,S_v\omega_v\rangle+\int\omega_v^TS_d\omega_v
       -2\nu\langle\Delta v,\Delta d\rangle . \tag{6}
$$
Za $J'$ mijenja se samo zadnji znak. Ekvivalentno uz $L=-\Delta$, $F_v=\Pi(v\times\omega_v)$ kubni dio je $\langle Ld,F_v\rangle+\langle Lv,\Pi(d\times\omega_v+v\times\operatorname{curl}d)\rangle$. U svakom je $d$ cijela sila, uključujući donore ispod reza. Jednakost u (5) i (6) za puni $J'$ omogućuje neovisnu numeričku provjeru.

## 4. CORE · potpisani blokovi

Neka je $a_j$ nerastući nenegativan, $B_j(f)=\int_{I_j} f'/R^2\,dt$ i $X_n(a)=\sum_{j<n}a_j B_j(J(v_j))$. Za $a_j=1$ ovo je traženi $X_n$. Po istom računu kao (3), $|B_j(J(v_j))-B_j(J(u))|\le5 C_j/2$. Za puni $J$, $e_i=J(u(t_i))/R_i^2$, vrijedi
$$
 \sum_{j<n}a_j B_j(J(u))=
 a_{n-1}e_n-a_0e_0+\sum_{i=1}^{n-1}(a_{i-1}-a_i)e_i
 +2\sum_{j<n}a_j\int_{F\cap I_j}(2H+2D/Z^2)\,d\rho,\quad H=Y/(2Z^2). \tag{7}
$$
Svi $e_i$ za $i>0$ su nenegativni. To izbjegava pretpostavku znaka skoka $J(v)$ pri promjeni reza. Na fronti $J\ge Y$, pa dobivamo
$$
 X_n(a)\ge 2b^2\sum_{j<n} a_j/m_j-a_0e_0-\tfrac52\sum_{j<n}a_j C_j . \tag{8}
$$
Za $a_j=(j+1)^{-2}$ čak i prošireni rez daje pogrešku $O(\log(1+n))$. Za svaki fiksni $l<n$ zbroj $a_j/m_j$ od $l$ do $n-1$ je barem $(\sum_{l\le j<n}1/(j+1))^2/\sum_{j\ge l}m_j$. Najprije $n\to\infty$, zatim $l\to\infty$. Time je **PROVED**
$$
 X_n(a)/\log^2(1+n)\longrightarrow+\infty .
$$
Analogno $X_n(1)/n^2\to+\infty$ čak i uz pogrešku $O(n^2)$. Oba su nužnosti iz iste energije, bez neovisne gornje informacije. U (7) pojavljuje se linearni moment $2H$ s dodatkom disipacije. [Raniji logaritamski test](PRIORITY_H_REGENERATION_SIGNED_BLOCKS.md) kontrolira drugi prosjek. Sam logaritamski prosjek ne daje gornju ogradu linearnog momenta.

## 5. GENESIS · neovisna gornja ograda iz pune jednadžbe

**PROVED.** Sljedeća procjena vrijedi i na putanjama bez rasta. Ne koristi (4), (7), (8) ni veličinu $S_j$. Za bilo koje solenoidalno polje $f$ pišimo
$$
 \mathcal B(f)=\|\Delta\omega_f\|_2^2,\quad
 \mathcal N(f)=\|S_f\omega_f\|_2^2-\int\omega_f^T\nabla^2p[f]\omega_f
 -2\nu\int(S_f)_{ik}\partial_i\omega_f\cdot\partial_k\omega_f .
$$
Ovdje $p[f]$ označava kvadratni oblik dobiven iz Poissonove jednadžbe u §3. Prije razlaganja uvijek je $p=p[u]$. Za $r=R_j,\ d_j=1+j$ uzmimo
$$
 L_j=c\, r^{3/10}d_j^{7/20},\qquad U_j=C_* r d_j^2,\qquad
 h=P_{L_j<|k|\le U_j}u .
$$
Za bilo koji fiksni $c>0$ i dovoljno velik $C_*$ ovisan o $\nu,c,Z_0$ vrijedi na cijelom $I_j$
$$
 \boxed{|\mathcal N(u)-\mathcal N(h)|
 \le d_j^{-1}\nu^2\mathcal B(u)+ C Zr^2d_j^2 .} \tag{9}
$$
Konstante mogu ovisiti i o $E_0$. Dimenzijske skale uključene su u konstante. Ovo je ocjena razlike kontrakcija, uključujući sve miješane članove punog tlaka. $\mathcal N(h)$ nije izvod duž skraćene evolucije. Posebno $U_j$ nije izbor reza za (2).

**Dokaz.** Stavimo $B=\mathcal B(u)$. Za svaki oštro frekvencijski ograničeni dio $f$ uključujući cijelo polje, Sobolev i interpolacija **u Fourierovom $L^2$** daju
$$
 \|\nabla f\|_4\lesssim Z^{5/16}B^{3/16},\quad
 \|\nabla\omega_f\|_{8/3}\lesssim Z^{5/32}B^{11/32},\quad
 \|\nabla\omega_f\|_2\lesssim Z^{1/4}B^{1/4}.
$$
Koriste se redovi $3/4,11/8,1$ iznad $\nabla f$. Nije potrebna $L^p$ omeđenost oštrog kuglastog projektora. Kvartični dio je četverolinearna kontrakcija omeđena produktom četiriju $\|\nabla f_i\|_4$. Za tlak se primjenjuje $L^2$ multiplikator $\partial_i\partial_k(-\Delta)^{-1}$ na produkt dvaju gradijenata, pa Cauchy s drugim parom. Kubični dio je omeđen s $C\nu$ puta produkt normi $4,8/3,8/3$ iz gornjeg retka.

Prvo uklonimo frekvencije iznad $U=U_j$. Svako teleskopsko mjesto iznad U dopušta zamjenu odgovarajuće norme s $C U^{-5/4}B^{1/2}$ za gradijent odnosno $C U^{-5/8}B^{1/2}$ za gradijent vrtložnosti. Interpolirajmo s prethodnom ocjenom tog mjesta, s udjelom nove ocjene $4/5$ u kvartiku, $2/5$ u kubiku na gradijentu i $4/5$ u kubiku na gradijentu vrtložnosti. Zbroj svih pogrešaka je najviše
$$
 C\big[Z/U+\nu(Z/U)^{1/2}\big] B .
$$
Kako je $Z\le2r$, povećanjem $C_*$ to je najviše $\nu^2 B/(2d_j)$.

Sada u preostalom polju uklonimo $\ell=P_{\le L_j}u$. Neka je $A=c_0\sqrt{2E_0} L_j^{5/2}$. Imamo $\|\nabla\ell\|_\infty,\|\omega_\ell\|_\infty\le A$ i $\|\nabla\omega_\ell\|_\infty\le L_j A$. U kvartiku spariti niski član s jednim $L^2$ gradijentom na istoj strani tlačnog multiplikatora, a druga dva uzeti u $L^4$. U kubiku koristiti $L^\infty, L^2,L^2$. Ukupna apsolutna pogreška je najviše
$$
 C\left[A Z^{9/8}B^{3/8}
 +\nu A Z^{1/2} B^{1/2}
 +\nu L_j A Z^{3/4}B^{1/4}\right].
$$
Young s ukupnim koeficijentom $\nu^2/(2d_j)$ uz B ostavlja najviše
$$
 C_\nu Z\left[d_j^{3/5} A^{8/5} Z^{4/5}
 +d_j A^2+d_j^{1/3}(L_j A)^{4/3}\right]\le C Zr^2 d_j^2 .
$$
Prvi eksponenti u zagradi daju točno $r^2 d_j^2$. U preostala dva člana manje potencije r pokrivaju svaki višak potencije $d_j$ jer $r=2^jZ_0$. To dokazuje (9). Cijena uz B dolazi iz zadnjeg člana (5), koji je na razini $\Delta\omega$. Ne koristi nikakvu rezervu iz jednadžbe za $\int |u|^3$.

**Jedan preostali potpis.** Za $a_j=d_j^{-2}$ definirajmo
$$
 \mathcal U_n=\sum_{j<n}a_j\int_{I_j}
 \frac{\mathcal N(h)-(2-d_j^{-1})\nu^2\mathcal B(u)}{R^2}\,dt . \tag{10}
$$
Iz (1), integracije po dijelovima na disjunktnim intervalima, (5) i (9) dobivamo neovisno
$$
 X_n(a)\le \mathcal U_n+C\int_0^{t_n}Z\,dt+\tfrac52\sum_{j<n}a_j C_j . \tag{11}
$$
Ovo je gornja ograda za **zajednički** potpisani integral. Desno je u energijskom članu samo jedna suma. Ni jedan negativni interval u (10) nije izbrisan. Razlika dvaju frekvencijskih računanja nije pretpostavljena malom nakon deriviranja. Kontrola vanjskih mjesta u (9) slijedi nakon globalne kompenzacije u (5). Krajnosti spektra u $\mathcal B(u)$ zadržane su u cijelosti s prikazanim koeficijentom.

**CONDITIONAL.** Po (8) i (11) nužno $\mathcal U_n/\log^2(1+n)\to+\infty$. Ograda odozgo reda $\log^2(1+n)$ duž bilo kojeg neograničenog podniza isključila bi beskonačnu putanju. Zbog $U_j/L_j\to\infty$ (9) još dopušta migraciju i razmaknute radijuse.

### Daljnji test prostorne koncentracije i orijentacije

Stavimo $G=\|\nabla h\|_4^2$, $x=G/(\nu\sqrt B)$,
$$
 c_4=\frac{\|S_h\omega_h\|^2-\int\omega_h^T\nabla^2p[h]\omega_h}{G^2},\qquad
 c_3=-\frac{\int(S_h)_{ik}\partial_i\omega_h\cdot\partial_k\omega_h}{G\sqrt B}.
$$
Nulte nazivnike definiramo nulom. Oba su koeficijenta uniformno omeđena. Za drugi koristimo Gagliardo–Nirenberg
$\|\nabla\omega_h\|_{8/3}^2\le C\|\omega_h\|_4\|\Delta\omega_h\|_2$.
Stvarni brojnik (10) je
$$
 \nu^2 B\,[c_4 x^2+2c_3 x-2+1/d_j]. \tag{12}
$$
Ako je $c_4<0$, cijeli je izraz nepozitivan za **svaki** $x\ge0$ čim $(c_3)_+^2\le(2-1/d_j)|c_4|$. Ako je $c_4=0,c_3\le0$, zaključak je isti. Općenito pozitivan višak traži $x\ge c'>0$, dakle istodobno $\|\nabla h\|_4^4\ge c'^2\nu^2 B$ i $B\le C_\nu Z^5$ po interpolaciji iz dokaza. Širina ili postojanost faze same to ne jamče. **OPEN** je koliko dugo i s kojim zajedničkim saldom može puni tok obnavljati (12). To je jedan preostali skalar ove redukcije. Ne tvrdimo optimalnost širine pojasa.

## 6. Veze sa zonskim, faznim i vremenskim računom

* [MID-MM-CYCLE](MIDDLE_CORE_MM_CYCLE_WIDTH_AND_RECORD_PRICE.md) zahtijeva sva tri položaja M,M,V. U (6) svako od triju mjesta dodatno ima kompletnu zamjenu stvarnom tangentom. U (9) uklonjeni su samo zbrojevi kontroliranih miješanih mjesta. Usporedivi M,M,V unutar pojasa i njihovi povrati ostaju.
* Za $J(v)$ pišimo $g_v=L F_v+DF_v^*Lv+2\nu L^2v$, $A(t)=a_jP_{>K_j}g_v/R(t)^2$ na $I_j$. Tada je $X_n(a)=\int\langle A,u_t\rangle$. Za $F=\Pi(u\times\omega)$ i $\mathcal H=F_t+\nu LF$ vrijedi $u_t(t)=e^{-\nu tL}u_t(0)+\int_0^t e^{-\nu(t-r)L} F_t(r)\,dr$. Stoga je točno
$$
 X_n(a)=\langle W_n(0),u_t(0)\rangle+
 \int_0^{t_n}\langle W_n(r),\mathcal H(r)-\nu LF(r)\rangle\,dr,\quad
 W_n(r)=\int_r^{t_n}e^{-\nu(t-r)L}A(t)\,dt .
$$
Ovo je adjungirani toplinski test na stvarnoj povijesti. $A$ je zamrznut za tu kontrakciju. Nije adjungirana derivacija mape prvih dosega. [Trzaj](MIDDLE_CORE_FULL_SOURCE_JERK_TIME_IBP.md) i [raniji adjungirani odziv](H_SIGNED_BLOCK_SOURCE_AUDIT.md) imaju svoje rubove i maske. Njihove ograde ne prenosimo množenjem neomeđenim $H$. Član $-\nu LF$ i početni rub se ne gube.
* Za bilo koju glatku particiju jedinice $\sum\chi_i=1$ možemo lokalizirati (5) **prije** integracije po dijelovima. U $\int\chi_i D_t f$ rub je $-\int f D_t\chi_i$ pri izdvajanju vremenske derivacije. U lokalnom transportu nastaje još $-2\nu\int\partial_l\chi_i\,\partial_l\omega\cdot T$. U lokalnom poništenju viskoznog srednjeg mjesta ostaju derivacije $\chi_i$. Zbroj svih tih rubova je nula tek nakon svih zona. Ekvivalentno za $J_i=\int\chi_i(\omega_v^TS_v\omega_v+\nu|\Delta v|^2)$ primijeniti produktno pravilo s $\partial_t\chi_i$, sve maske, puni tlak i stvarne skokove $J_i$ na rezovima. U adjungiranom prikazu umetanje $\sum_i\chi_i(r)=1$ na izvoru i $\sum_l\chi_l(t)=1$ na prijemu daje sve parove, uz projektore u izvornom redoslijedu. Na svakom dodatnom međuvremenu identična particija u semigrupi zadržava sve lance. Nikakva komutacija oznake s Lerayem nije potrebna.
* [MID-ZONE-ABSOLUTE](MIDDLE_CORE_ABSOLUTE_GROWTH_RECORD_ZONE_HANDOFF.md) ograničava potpisanu preraspodjelu nenegativne pohrane. $J_i$ nije takva pohrana i nema naslijeđenu ogradu 2. [Ponovljeni donor](MIDDLE_CORE_REPEATED_DONOR_PRESSURE_DEFICIT.md) ograničava ponovnu uporabu povijesnog impulsa. U (12) tlak je trenutna kontrakcija svih parova iz pojasa uz pogrešku (9). To su različiti testovi istog polja. Ni jedan se ne dodaje kao novi izvor.
* [Fazna postojanost](MIDDLE_CORE_RESONANCE_TRIAD_PHASE_AND_REGENERATION.md) i [konačni kontratest](THETA_FINITE_COHERENT_PREFIX.md) pokazuju zašto se neočuvanje pojedinačnog pozitivnog predznaka ne može pretvoriti u (11) bez kontrole novih trojki. U (10) prozor je u frekvenciji, bez izbora stalnog donora ili prostorne zone.

**Zaključak.** (3) i (8) su rubno-energetski rezultati. (5), (9), (11) i procjena koeficijenata u (12) dobiveni su bez pretpostavke njihove nužne divergencije. Univerzalna ograničenost (10) ostaje otvorena.
