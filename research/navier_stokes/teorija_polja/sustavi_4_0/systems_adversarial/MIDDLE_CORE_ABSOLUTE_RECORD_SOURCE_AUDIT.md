# DRNAS — tko može obnavljati apsolutni rekord nakon primopredaje?

**GLOBAL REGULARITY — OPEN.** Nastavak [apsolutnog rasta](MIDDLE_CORE_ABSOLUTE_GROWTH_RECORD_ZONE_HANDOFF.md) iz 5e698899 i registra 8fc82f59. [NEMESIS, rezultati i reprodukcija](absolute_record/README.md).

**Rezultat.** Na rastućem rekordu može se izostaviti, uz ukupnu pogrešku ograničenu običnom energijom, čitav rad dovoljno slabe vrtložnosti, jako udaljenih i jako bliskih parova te geometrijski slabih parova. Preostaje potpisani rad jakih, bliskih, dovoljno zakrenutih parova umanjen za stvarnu difuziju. Drugi izvod uklanja proizvoljno gibanje svake lokalne jezgre kao krutog tijela i dio brzine koji ovisi o lokalnoj vrtložnosti. To daje uvjete na relativno gibanje **unutar** jezgri. Nijedan od tih uvjeta još nije dokazan za svako početno polje.

## 1. CORE — dvije neovisne provjere sata

Na svakom glatkom prefiksu $[a,t]$ neforsirane 3DNS na $\mathbb R^3$ pretpostavljamo konačnu energiju, dovoljnu regularnost za navedene integracije i $\nu>0$. Neka su

$$
 E=\tfrac12\|u\|_2^2,\quad Z=\tfrac12\|\nabla u\|_2^2=\tfrac12\|\omega\|_2^2,\quad
 Y=Z',\quad E'=-2\nu Z,\quad Z_0=Z(a)>0,
$$
$$
 R(s)=\max_{a\le v\le s}Z(v),\quad \rho=\log(R/Z_0),\quad
 h=1+\rho,\quad w=1/h,\quad B=Rh,\quad L=\log h .
$$

Ovdje $H$ znači pohranu gradijenta visokog pojasa. Raniji normalizirani rast je $Y/(2Z^2)$. Za nulto početno polje nastavak je trivijalan. Maksimum je lokalno apsolutno kontinuiran. Izvan kontakta je lokalno stalan, na kontaktu mu je desni izvod $\max(0,Y)$. Stoga za $\mathcal F=\{Z=R,\ Y>0\}$ vrijedi $d\rho=1_{\mathcal F}Y\,ds/Z$ gotovo svuda, uključujući nultu stopu na ravnim dijelovima. Nema atomâ pri ponovnom dodiru.

Za $H_i\ge0,\ \sum_i H_i=H\le Z$ i $q_i=H_i/R$ prvo primijenimo pravilo za umnožak $H_i=Rq_i$. Neovisno, na svakom podintervalu $[b,c]$ vrijedi točno

$$
 \frac{H_i(c)-H_i(b)}{R(c)}
 =q_i(c)-q_i(b)+q_i(b)(1-R(b)/R(c)).
$$

Budući da je $R$ pozitivan i kontinuiran, zbroj na sve sitnijoj podjeli daje istu mjeru $dH_i/R=dq_i+q_i\,d\rho$. Dostatna je lokalno BV pohrana s dogovorom o desnoj vrijednosti. Skok je točno $\Delta H_i/R=\Delta q_i$ na nepromijenjenom rekordu. Za $(b,t]$ slijedi

$$
 W_i=\int \frac{dH_i}{B}=A_i+B_i,\quad
 A_i=\int w q_i\,d\rho,\qquad
 B_i=[w q_i]_b^t+\int q_i\,d(-w).                         \tag{1}
$$

Pozitivni vektor $w(t)q(t)+\int q\,d(-w)$ i početni $w(b)q(b)$ imaju mase najviše $w(b)$ svaki. Stoga $\sum_i |B_i|\le2w(b)$ i $|\sum_i B_i|\le w(b)$. To vrijedi i za prebrojivo mnogo fiksno indeksiranih oznaka uz nule za neaktivne i zbroj po (1), odnosno izravno za apsolutno sumabilne stope. Grupiranje ili promjenu oznaka treba uključiti u stvarni $dH_i$. Nema ograde na $\sum_i\int w|dq_i|$ niti na apsolutni promet svih parova. Za uniju razdvojenih intervala svako pojavljivanje ima oba ruba iz (1).

Za $H>0$ vrijedi $q_i=r_i q,\ r_i=H_i/H,\ q=H/R$. Kod glatkog gibanja $dq_i=r_i\,dq+q\,dr_i$. Samo drugi zbroj nestaje pri zbrajanju zona. Pri skoku vrijedi simetričan oblik $\Delta q_i=\bar r_i\Delta q+\bar q\Delta r_i$ sa sredinama krajeva. Pri $H=0$ dovoljan je (1). Dakle ni izvan rekorda nije svaka promjena čista prostorna preraspodjela.

U nastavku su integrali od $a$ do $t$ osim gdje je označeno drukčije. Zbrojimo (1), pišimo $B_H=\sum_i B_i$ i uvedimo manjak pohrane $\mathscr L=\int(1-H/R)w\,d\rho$. Dobivamo

$$
 W_H=L-\mathscr L+B_H
     =\int_{\mathcal F}\frac{P-D}{B}\,ds-\mathscr L+B_H,
 \qquad P=\int\omega\cdot S\omega,\quad D=\nu\|\nabla\omega\|_2^2,\quad Y=P-D . \tag{2}
$$

Druga jednakost koristi vrtložnost **cijelog** polja. Na $\mathcal F$ vrijedi $(P-D)/B=L'$. Za $H=Z$ je $B_Z=\int_{\mathcal F^c} Y/B\,ds\in[-1,0]$, na kraju s $Z=R$ je nula. Sve negativne epizode i ponovni usponi ušli su kroz rubove. Za opći $H$ ne zamjenjujemo $\int_{\mathcal F}dH/B$ integralom ukupnog $Y$ na istom skupu.

Ako je niskofrekvencijski manjak multiplikatora podržan u $|k|\le K$, onda

$$
 0\le \mathscr L\le E(a)\int \frac{K^2}{R}w\,d\rho .      \tag{3}
$$

Desno je jednoliko konačno za fiksni rez, $K\lesssim R^\alpha,\ \alpha<1/2$, ili $E(a)K^2/R\lesssim h^{-p}$ uz $p>0$. Tada je cijena $L-O(1)$ nužna za neograničen rekord. Za slobodan pomični rez to se ne smije pretpostaviti. Primjerice, biranje dovoljno visoke granice da ostane najviše polovica $Z$ dopušta $A_H\le L/2$. Na $\mathbb R^3$ takav se rez može glatko majorirati na svakom glatkom prefiksu iz $\|\Delta u\|_2^2/(2K^2)\le Z/2$. Za samu kontradikciju uz $c<1$ dostaje i $\mathscr L=o(L)$.

## 2. GENESIS — puni lokalni saldo i pomični rez

Neka $v=P_H(s)u$, uz realni simetrični kontraktivni Fourierov multiplikator $m$, $\sum_i\chi_i=1,\ \chi_i\ge0$, te $H_i=\frac12\int\chi_i|\nabla v|^2$. Neka $u=\sum_p u_p$ bude stvarna solenoidalna podjela na pojaseve. Pišimo

$$
 F_{pq}=-\Pi[(u_p\cdot\nabla)u_q]=-(u_p\cdot\nabla)u_q-\nabla p_{pq},
 \qquad p_{pq}=\sum_{l,k}\mathcal R_l\mathcal R_k(u_{p,l}u_{q,k}) .
$$

Za lokalizaciju već projicirane sile kakva se koristi u zonskom računu uzmimo

$$
 C_{i\leftarrow j;pq}=\int\chi_i\nabla v:\nabla P_H\Pi(\chi_j F_{pq}) .
$$

Druga projekcija vraća solenoidalnost lokaliziranom izvoru. Njezin dodatni gradijent nestaje tek nakon zbroja po $j$. Drugi odabir lokalizacije mijenja pojedine kanale. Uz glatke markere i rez stvarna je jednadžba

$$
 H_i'=\sum_{j,p,q} C_{i\leftarrow j;pq}
 -\nu\int\chi_i|\nabla^2v|^2
 +\tfrac12\int(\partial_s\chi_i+\nu\Delta\chi_i)|\nabla v|^2
 +\int\chi_i\nabla v:\nabla\dot P_H u .                   \tag{4}
$$

Za materijalne zone $\partial_s\chi_i=-u\cdot\nabla\chi_i$. Gradijent konvekcije sadrži i transport i produkt gradijenata $\partial_d u_{p,l}\partial_l u_q$. Oba poretka $p,q$, povratni primatelji i svi križni produkti primateljskih pojaseva ostaju u (4). Za beskonačne razvoje uzeti konvergentne parcijalne sume u normama glatkog prefiksa. Tlak unutar projiciranog rada ne dodaje se još jednom.

Zbrajanje daje

$$
 H'=N_H-\nu\|\Delta v\|_2^2+M_H,\quad
 N_H=\langle\nabla v,\nabla P_H\sum_{pq} F_{pq}\rangle,\qquad
 M_H=\tfrac12\int |k|^2\partial_s|m|^2|\widehat u|^2\,dk .  \tag{5}
$$

Uz unitarnu Fourierovu normalizaciju, za oštri sferni rez i regularan trag je $M_H=-\dot K K^2\int_{|k|=K}|\widehat u|^2\,d\sigma/2$. Lokalno se za glatki lokalizirani test u dvostrukom Fourierovu integralu diferenciraju **obje** noge $1_{|k|>K}1_{|l|>K}$, svaka daje $-\dot K$ puta svoj površinski integral s drugom nogom zadržanom. Za konstantan marker prvo se sažme dijagonalni izraz u (5). Bez traga ili regularnosti uzeti stvarne razlike pohrane i (1) kad je BV, bez formalnog množenja distribucija. Na skoku maske i markera zajedno knjiži se cijela razlika dviju pohrana.

Ograda (3) kontrolira pohranu, ne broj ponovnih korištenja niskog pojasa. Za monoton rast oštrog reza znamo $M_H\le0$ po predznaku. Kod svakog pomičnog reza cilj se odnosi na (5) uključujući $M_H$.

## 3. Koliko puta može isti donor ponovno hraniti rekord?

Rad cijele jednadžbe smije se analizirati na $\mathcal F$ zbog (2). Uvedimo fiksni $\gamma>0$ takvih jedinica da je $\Lambda=\gamma B$ frekvencija u vremenu. Jedina integralna procjena koja će trebati jest

$$
 \int_{\mathcal F}\frac{Z\Lambda}{B}\,ds
 \le \frac{\gamma}{2\nu}\big(E(a)-E(t)\big).               \tag{6}
$$

To je primjena energetskog identiteta na zajedničku majorantu. Svi sljedeći alternativni testovi procjenjuju isti rad. Njihove disipacije ili navodne uštede ne zbrajaju se.

**Frekvencijski test.** Uzmimo sve trijade u $P=\langle-\Delta u,F\rangle$ u kojima je najmanji radijus $\le k_*=(\Lambda/\sqrt{E(a)})^{2/5}$. U kinetičkom obliku transporta zamjena primatelja i transportirane noge mijenja predznak. Za $k+p+q=0$, uz $q$ transportera, nakon simetrizacije stoji razlika $|k|^2-|p|^2$ pomnožena s $p\cdot\widehat u(q)$. Ako je $q$ najmanji, razlika je najviše $2|q|\max(|k|,|p|)$. Inače koristimo $|p\cdot\widehat u(q)|\le\min(|k|,|p|)|\widehat u(q)|$. Dvije veće noge su usporedive s faktorom dva. Stoga Cauchy na njima daje

$$
 |P_{\min\le k_*}|\le C Z\int_{|k|\le k_*}|k||\widehat u(k)|\,dk
 \le C Z k_*^{5/2}\sqrt{E(a)}=C Z\Lambda .                \tag{7}
$$

Simetrija je dopuštena jer skup trijada sadrži oba smjera. Ista se ocjena ne izvodi za izdvojeni $M,M\to H$ ni za samo jedan primateljski marker. Vidi i [provjeru simbola](CORE_VARIANCE_REGENERATION_AUDIT.md). Iz (6) i (7) svaki fiksno ograničeni pojas, uz sve svoje partnere i sve povratke, ima konačan doprinos nakon te simetrizacije. Za bilo koji fiksni rub možemo povećati $\gamma$ jednom na početku. Donor definiran pomičnom zonom može u međuvremenu sam prijeći u visoke frekvencije.

## 4. Prostorni test — nužni parovi na stvarnim rekordima

Ovdje račun počinje ponovno od (2). Stavimo $f=|\omega|$, $e=\omega/f$ na $f>0$ i nula drugdje, $A=\|\nabla\omega\|_2^2$. Iz pune jednadžbe za vrtložnost slijedi $P=\int\omega\cdot(\omega\cdot\nabla)u$. Tlak nestaje curlom pune jednadžbe. Iz Biot–Savartova zakona s $r=x-y$ i $u(x)=(4\pi)^{-1}\int\omega(y)\times r/|r|^3\,dy$ dobiva se

$$
 P=\frac{3}{4\pi}\iint f(x)^2 f(y)\frac{g(x,y)}{|r|^3}\,dy\,dx,\qquad
 g=(e(x)\cdot\widehat r)\ e(x)\cdot(\widehat r\times e(y)).             \tag{8}
$$

Derivacija radijalnog faktora daje minus, zamjena redoslijeda vektorskog produkta drugi minus. Izotropni kontaktni dio i antisimetrični dio nestaju pri kontrakciji. Singularnost je ovdje apsolutno integrabilna za glatko polje po procjeni razlika ispod. Faktor $|g|\le|e(x)\times e(y)|$ zadržava i geometriju spojnice. Umetanje $\chi_i(x)\chi_j(y)$ broji svaki uređeni par s ukupnom težinom jedan. Ovo je rastvaranje globalne deformacije. Pojedini par nije identičan kanalu s lokaliziranim tlakom u (4).

**Teorem o ograničenom ostatku.** Na $\mathcal F$ definirajmo

$$
 \tau=\gamma Z,\quad \xi=\frac{D}{Z\Lambda},\quad
 b=(\sqrt{Z}/\Lambda)^{2/3},\quad
 l=\min\left(b,\frac{\nu^2}{Z(1+\xi)}\right),\quad
 a_*=\sqrt{\frac{\nu\Lambda}{Z(1+\xi)}} .
$$

Označimo s $\mathcal P$ parove za koje **istodobno** vrijedi

$$
 l\le |r|<b,\quad f(x)>\tau,\quad f(y)>\tau,\quad
 |g|>a_*\sqrt{|r|}.
$$

Neka $P_*$ bude potpisani integral (8) na $\mathcal P$. Za komplement vrijedi čak i uz apsolutnu vrijednost unutar integrala

$$
 |P-P_*|\le C Z\Lambda,\qquad
 \left| W_H-\int_{\mathcal F}\frac{P_*-D}{B}\,ds\right|
 \le |B_H|+\mathscr L+C\gamma(E(a)-E(t))/(2\nu).            \tag{9}
$$

**Dokaz.** Na rastućem rekordu $D<P\le C Z^{3/4} A^{3/4}$ po Hölderu, $\|\nabla u\|_2=\|\omega\|_2$ i interpolaciji $L^4$. Slijedi $A\le C Z^3/\nu^4$. Zato je $b/l$ najviše polinom u $1+Z/Z_0$, s konstantama koje ovise o fiksnim podacima, pa je $\log(b/l)\le C h$. Procijenimo disjunktne dijelove redom.

1. Za $|r|\ge b$ Cauchy u $y$ daje $C Z\sqrt Z\,b^{-3/2}=C Z\Lambda$.
2. Za $|r|<l$ u produktu s $e(x)$ možemo zamijeniti $\omega(y)$ razlikom $\omega(y)-\omega(x)$. Translacija košta najviše $|r|\sqrt A$ u $L^2$. Kako je $\|f\|_4^2\le C Z^{1/4}A^{3/4}$, radijalna integracija daje $C l Z^{1/4} A^{5/4}\le C(l Z/\nu)A\le C D/(1+\xi)\le C Z\Lambda$. Tu nije utrošen dio difuzije iz salda.
3. Na preostalom prstenu s barem jednim slabim krajem integral u $x$ za dani $r$ je $\le C\tau Z$. Kad je slab primatelj, koristimo $f(x)^2\le\tau f(x)$ i Cauchy na oba kraja. Kad je slab donor, koristimo $f(y)\le\tau$. Rezultat je $C\tau Z\log(b/l)\le C Z\Lambda$.
4. Na ostatku s $|g|\le a_*\sqrt{|r|}$ potencijal s jezgrom $|r|^{-5/2}$ preslikava $L^2$ u $L^3$ po Hardy–Littlewood–Soboljevu. Uz $\|f\|_3^2\le C\sqrt{Z A}$ doprinos je $\le C a_* Z\sqrt A=C Z\Lambda\sqrt{\xi/(1+\xi)}$.

Sad se (6) primijeni jednom na zbroj. Nema derivacije indikatora jer rastavljamo izvor u svakom času. Apsolutne procjene na odbačenom dijelu vrijede i nakon zbroja apsolutnih doprinosa prostornih parova zona s nenegativnom particijom. Za komplement nije dopušteno zamijeniti potpis pozitivnim dijelom u identitetu.

Oba kraja preostalog para moraju biti u skupu volumena najviše $2Z/\tau^2$ i na udaljenosti ispod $b\to0$ kad $R\to\infty$. To ne ograničava putanju njihova centra. Ista oznaka može se vratiti proizvoljno često, ali ne može sama platiti divergentni izvor dok joj je vrtložnost ispod praga. Pragovi su testovi na gotovoj putanji, bez nametanja prostorne lokalizacije Fourierovih pojaseva.

**Uži test uz mjerljivu cijenu difuzije.** Zamijenimo $l$ s $\min(b,\epsilon\nu^2/Z)$, $0<\epsilon<1$, a $a_*$ s $\sqrt{\nu\Lambda/Z}$, i nazovimo taj rad $P_\epsilon$. Isti dokaz daje za $J_D=\int_{\mathcal F}D/B\,ds$ nužnost

$$
 \int_{\mathcal F}P_\epsilon/B\,ds\ \ge\
 L+(1-C\epsilon)J_D-C_{\rm data}\sqrt{J_D}-C_{\epsilon,\rm data}.        \tag{10}
$$

Naime sitni rad je $\le C\epsilon D$, a geometrijski slab je $\le C\sqrt{Z\Lambda D}$ pa se primjenjuje Cauchy s (6). Koeficijent $C$ uz $\epsilon$ ne ovisi o $\epsilon$. To je drugi test iste disipacije. $J_D$ nije unaprijed ograničen.

## 5. Koji dio preostalog rada preživi vlastitu difuziju?

Neka je $a(x)$ unutarnji $y$-integral iz (8) na $\mathcal P$ uključujući $3/(4\pi)$ i bez $f(x)^2$. Razdvojimo iznos i smjer vrtložnosti te uvedimo

$$
 V=a-\nu|\nabla e|^2,\qquad
 T_Q=\int_Q(f^2 V-\nu|\nabla f|^2).
$$

Na nulama uzimamo $V=0$. Jednakost $|\nabla\omega|^2=|\nabla f|^2+f^2|\nabla e|^2$ vrijedi gotovo svuda, uz standardno pravilo za derivaciju na skupu nula. U svakom trenutku razdijelimo prostor na disjunktne kocke $Q$ stranice $d=\sqrt{\nu/\Lambda}$. Time se dijeli trenutni integral, bez derivacije pomične lokalne pohrane. Egzaktno $\sum_Q T_Q=P_*-D$.

Na svakoj kocki uzmimo gornji rub Neumannove kvadratne forme

$$
 \lambda_Q=\sup_{0\ne z\in H^1(Q),\, \int_Q V_-z^2<\infty}
 \frac{\int_Q(V z^2-\nu|\nabla z|^2)}{\int_Q z^2}.
$$

Može se definirati i kao silazni limes za $V$ odrezan odozdo na $-m$. Na fiksnom prefiksu $V_+$ je ograničen preko prstena $l>0$. Za identifikaciju limesa na jednoj kocki uzmemo normirane približne maksimizatore. Donja ograda slijedi iz testa stvarnim $f$ ili iz $V=0$ na praznoj kocki. Zato su gradijenti omeđeni, a kompaktni prijelaz u $L^2(Q)$ i potom monoton prijelaz u negativnom dijelu daju navedeni supremum. Nakon skaliranja na jediničnu kocku za svaki konačan rez dovoljan je prebrojiv gust skup, pa je rub mjerljiv. Nema pretpostavke uniformne kompaktnosti uz singularno vrijeme.

Pišimo $m_Q=\int_Q f^2$, $\delta_Q=\lambda_Qm_Q-T_Q\ge0$. Na kockama s $\lambda_Q\le\Lambda$ ukupan rad odozgo je najviše $2\Lambda Z$. Jednostavan dovoljan lokalni test je $\|V_+\|_{L^{3/2}(Q)}\le\nu/C_S$, jer

$$
 \|z\|_{6,Q}^2\le C_S(\|\nabla z\|_{2,Q}^2+d^{-2}\|z\|_{2,Q}^2).
$$

Slijedi na svakom kandidatu s neograničenim rekordom

$$
 \boxed{\quad \int_{\mathcal F}\frac{1}{B}
 \sum_{\lambda_Q>\Lambda}(\lambda_Qm_Q-\delta_Q)\,ds\ \ge\ L-C_{\rm data}.\quad}   \tag{11}
$$

To je nužnost za potpisani rad na preostalim kockama, s punim gubitkom stvarnog smjera. Komplement je ograničen **odozgo**, njegova apsolutna vrijednost nije ovdje procijenjena. Za egzaktni saldo treba vratiti i $\sum_{\lambda_Q\le\Lambda}T_Q$. Ne donosimo zaključke iz samoga postojanja velike svojstvene vrijednosti.

**Dokazane dovoljne podklase.** Nastavak slijedi ako je lijeva strana (11) $\le cL+C$ s $c<1$, čak i na nizu s $L\to\infty$. Neovisan jači test je takva ograda samo na masi $\sum_{\lambda_Q>\Lambda}\lambda_Qm_Q$ bez $\delta_Q$. Primjerice, dovoljna je konačnost

$$
 \int_{\mathcal F} Z\sum_Q\frac{m_Q}{2Z}
       \left(\frac{\lambda_Q}{\Lambda}-1\right)_+ ds <\infty .
$$

Ovo dopušta neograničene iznimne rubove na malim masama. Uniformni $\sup_Q\lambda_Q\le C\Lambda$ je poseban slučaj po (6). Nijedna pretpostavka nije potrebna izvan $\mathcal F$. Razlog zaključka je standardni lokalni nastavak iz ograničene $H^1$ norme pri pozitivnoj viskoznosti i konačnoj energiji. Za proizvoljnu putanju ostaje otvorena zajednička kontrola mase, poravnanja i vremena na iznimnim kockama.

## 6. Neovisni test — oduzimanje prijenosa, rotacije i povratka iste jezgre

Ponovno krećemo od **cijelog** $P-D$. Neka $\Omega=\{f>\Lambda\}$, $z=(f-\Lambda)_+ e$. Odsijecanje je 1-Lipschitz na vektorima i $\|\nabla z\|_2^2\le A$. Ostatak testne funkcije ima normu najviše $\Lambda$ po točki pa

$$
 P=P_z+E_z,\quad P_z=\int z\cdot(\omega\cdot\nabla)u,\qquad
 |E_z|\le\Lambda\|\omega\|_2\|\nabla u\|_2=2Z\Lambda .
$$

U svakoj povezanoj komponenti $G$ od $\Omega$ integral po dijelovima daje

$$
 P_z=-\sum_G\int_G (u-b_G)\cdot(\omega\cdot\nabla) z.       \tag{12}
$$

Ovdje je dopušteno ukloniti istodobno

$$
 b_G=c_G+O_G(x-x_G)+\nabla_z\Phi_G(z),\qquad O_G^T=-O_G ,
$$

za proizvoljne trenutne konstante, krutu rotaciju i glatki potencijal s ograničenom derivacijom na rasponu $z$. Doista, $\operatorname{div}\omega=0$, $z\cdot O_G\omega=0$ i $\nabla_z\Phi_G(z)\cdot(\omega\cdot\nabla)z=\omega\cdot\nabla(\Phi_G(z)-\Phi_G(0))$. Sve granične vrijednosti testova su nula. Za glatka polja koja nestaju u beskonačnosti to slijedi aproksimacijom rezom na $\Lambda+\varepsilon$ unutar $G$ i zatim u $H^1_0(G)$, bez pretpostavke glatke plohe praga. Za prebrojivo mnogo komponenti traži se konačna ukupna ponderirana norma, što uvijek dopušta $b=0$. Dopušten je i ograničeni glatki $c_G(x)$ takav da $(\omega\cdot\nabla)c_G=0$ u komponenti. To uklanja zajedničku brzinu duž vrtložnih linija kad takva funkcija postoji. Ništa se ovdje ne diferencira u vremenu.

Za $V_b=\sum_G\int_G f^2|u-b_G|^2$ slijedi egzaktni kvadrat uz konvenciju $(\nabla z)_{ij}=\partial_j z_i$,

$$
 P_z-D=\frac{V_b}{4\nu}
 -\nu\sum_G\int_G\left|\nabla z+\frac{(u-b_G)\otimes\omega}{2\nu}\right|^2
 -\nu(A-\|\nabla z\|_2^2).                                 \tag{13}
$$

To su dva dijela iste disipacije. Za konstantu $b_G$ optimalna je srednja brzina s težinom $f^2$. Doprinos je tada
$$
 \frac{\int_{G\times G} f(x)^2 f(y)^2|u(x)-u(y)|^2\,dx\,dy}{2\int_G f^2}.
$$

Čisto premještanje mnogo jezgri ili njihovo kruto okretanje ne daje taj izvor nakon optimizacije (12). Računa se relativna brzina unutar svake komponente, uključujući utjecaj svih ostalih jezgri na nju. Dopuštene funkcije mogu se birati mjerljivo ili uzeti infimum po prebrojivoj familiji mjerljivih kandidata. Mjerljivost komponenti otvorenih presjeka može se dobiti preko lanaca racionalnih kugli čije su zatvorene kugle u $\Omega$, s prvom kuglom po indeksu kao oznakom.

**Posljedica.** Svaki neograničen rekord zahtijeva $\int_{\mathcal F}V_b/(4\nu B)\,ds\ge L-C_{\rm data}$ za svaki takav izbor. Zato je $V_b\le C\nu Z\Lambda$ na fronti dovoljan uvjet nastavka. Dovoljno je i da integral bude $\le cL+C$, $c<1$. Kontrola srednje brzine središta sama nije u tom uvjetu.

**Dodatna lokalna provjera.** Neka su $G'$ komponente nižeg praga $\{f>\Lambda/2\}$, $g_0=(f-\Lambda/2)_+$. Na $\Omega$ vrijedi $f\le 2g_0$. Po Hölderu i Soboljevu za nultu ekstenziju s $G'$ vrijedi

$$
 \int_{\Omega\cap G'} f^2|u-b|^2
 \le 4 S_0 \|u-b\|_{3,\Omega\cap G'}^2\int_{G'}|\nabla g_0|^2,\qquad
 \|g\|_6^2\le S_0\|\nabla g\|_2^2.
$$

Ako je $\|u-b\|_{3,\Omega\cap G'}\le\nu/(2\sqrt{S_0})$ za sve takve komponente, (12) i Cauchy daju $P_z\le\nu A$. Na takvim vremenima ostaje samo $2Z\Lambda$ odozgo. Ocjena se može primijeniti i po pojedinim dobrim $G'$ uz njihovu vlastitu $\nu\int_{G'}|\nabla\omega|^2$. U tom slučaju zadržati **samo** pripadne preostale komponente s njihovom difuzijom, uključujući sve unutarnje povratke. Kad se prijašnja zona raspadne i obnovi, nijednom njezinu dijelu ne pripisuje se puna energija.

## 7. Egzaktna veza s ranijim koeficijentom 3/2

U oznakama [sata prvog prolaza](FIRST_PASSAGE_RECORD_NORMALIZED_WINDOW_CLOCK.md) neka su $n=\omega/\sqrt{2Z}$, $\alpha=Y/(2Z)$, $\mu=\alpha+2\nu\|\nabla n\|_2^2$, $A_c=\mu\sqrt Z/R^{3/2}$, $h_0>0$ s $h_0\ge A_c(a)$, $\mathcal J=\{A_c>h_0\}$, $L_c=\log(\max(h_0,A_c)/h_0)$. Za puni brojnik $R_{\rm exact}=\mu'+\alpha\mu$ imamo na aktivnom skupu

$$
 (\log A_c)'=R_{\rm exact}/\mu-\tfrac32\rho' .
$$

Množenje s $w$, odrezani lančani zakon i (2) daju točno

$$
 \int_{\mathcal J} w\frac{R_{\rm exact}}{\mu}\,ds
 =\tfrac32\left(W_H+\mathscr L-B_H-\int_{\mathcal J^c}w\,d\rho\right)
 +[w L_c]_a^t+\int L_c\,d(-w).                            \tag{14}
$$

Na $\mathcal F\setminus\mathcal J$ vrijedi $0<Y/(2Z^2)\le\mu/Z\le h_0$ pa je izostali napredak najviše $h_0 E(a)/\nu$. Nema dijeljenja na $\mu=0$. Završni aktivni rub i težinski integral ostaju čak i s mnogo dovršenih epizoda.

Za $R_{\rm fresh}$ desnoj strani (14) treba **dodati** $\int_{\mathcal J}w(R_{\rm fresh}-R_{\rm exact})/\mu\,ds$. Samo uz prethodnu [jednostranu procjenu na prefiksima](MIDDLE_CORE_HEAT_RATE_SIGNED_LEVERAGE_BRIDGE.md) taj dodatak ima ogradu odozdo $-C$ preko integracije po dijelovima s padajućim $w$. Nije jednak nuli po definiciji. Koeficijent 1 pripada (2), a $3/2$ dolazi iz eksponenta $R^{-3/2}$ u (14).


## 8. Zajednička nužnost na istom visokom polju i u istim trenucima

U međuvremenu je na main dodan [visoki samostalni rad i helički Gram](MIDDLE_CORE_HIGH_SELF_RECORD_HELICAL_GRAM_GATE.md), 18615f36. Ovdje spajamo uvjete **prije** vremenske integracije. Rezultat je jači od odvojenih nužnosti za različite skupove vremena.

### 8.1. Odabir vremena s kontroliranim gubitkom

Koristimo samo osnovni zamrznuti rez $K_j=K_0 2^{2j/5}$ od prvog dodira $R_j=2^jZ_0$ do prvog dodira $2R_j$. Na $I_j$ pišimo $v=P_{>K_j}u$, $X=\|\nabla v\|_2^2/2\le Z\le2R_j$, $D_v=\nu\|\Delta v\|_2^2$, $Q_v=\langle-\Delta v,F_v\rangle-D_v$, $F_v=-\Pi(v\cdot\nabla v)$. Riječ je o kontrakciji na istom stanju punog fluida. Miješani ulazi ostaju u jednadžbi za $v$ i svim kasnijim stanjima. Na cijelom $I_j$ vrijedi

$$
 |Y-Q_v|\le C R_j Z,\qquad
 \int_{I_j\cap\mathcal F}Y\,ds=R_j,\qquad m_j=\int_{I_j} Z\,ds .    \tag{15}
$$

Prva procjena slijedi i iz (7) pri $k_*=K_j$ i $\nu\|\Delta P_{\le K_j}u\|^2\le2\nu K_j^2 Z$. Druga slijedi iz integrala $dR$, uključujući sve izlaske i povratke.

Radi čitljivosti neka su $\beta$ udaljenost $-\Delta v$ od raspona $v,\omega_v$ podijeljena s $\|\Delta v\|_2$, $\gamma_F$ kosinus između tog ortogonalnog ostatka i $F_v$, $a_0,a_1$ relativne udaljenosti $\omega_v$ od raspona $v$ u $L^2,\dot H^1$ redom. Nulti nazivnici daju nulti proizvod. Neka $M_K=\sup_x\|v\|_{3,B(x,c/K_j)}$, $\kappa=(\gamma_F)_+\beta a_0$. Zadržimo skup

$$
 \Theta_j= I_j\cap\mathcal F\cap
 \{\kappa>\eta_0 R_j^{-1/4},\quad
 (\gamma_F)_+\beta a_1 M_K>\nu/C_L\},                       \tag{16}
$$

uz fiksni $\eta_0>0$ i konstantu iz lokalne Soboljevljeve ocjene u povezanom radu. Ukratko, $F_v$ je okomit i na $v$ i na $\omega_v$, a $F_v=\Pi[v\times(\omega_v-rv)]$ za svaki skalar $r$. Agmon i minimizacija u $L^2$ daju $(Q_v)_+\le C\nu^{-3}\kappa^4 X^3$. Lokalni Hölder i Soboljev na kockama stranice $1/K_j$ pa visoka potpora $\omega_v-rv$ daju $\|F_v\|_2\le C_L M_K a_1\|\Delta v\|_2$. Zato pri padu prvog testa $(Q_v)_+\le C R_j Z$, a pri padu drugog $Q_v\le0$. Na izostalom dijelu fronte slijedi $0<Y\le C R_j Z$. Dakle

$$
 \left|1-\frac{1}{R_j}\int_{\Theta_j} Q_v\,ds\right|\le C m_j .           \tag{17}
$$

Zadržan je i negativan $Q_v$ unutar $\Theta_j$. Ovdje ne tvrdimo da su na $\mathcal F^c$ diferencijalne stope malene. Cijeli njihov doprinos ukupnom $Z$ između rekorda jednak je nuli. Za visoku pohranu vrijede točno (1)–(5) s rubom pri svakoj promjeni $K_j$.

### 8.2. Ista komponenta, isti prostorni par i ista difuzija

Sada se **sve** prostorne varijable iz §§4–6 odnose na $v$, s $f=|\omega_v|$, $e=\omega_v/f$. U ovom odjeljku rabimo pragove
$$
 \Lambda_j=\gamma R_j,\quad \tau_j=\Lambda_j/(1+j),\quad
 b_j=(\sqrt{R_j}/\Lambda_j)^{2/3},\quad
 \xi_j=D_v/(R_j\Lambda_j),\quad
 l_j=\min(b_j,\nu^2/[R_j(1+\xi_j)]),\quad
 a_j=\sqrt{\nu\Lambda_j/[R_j(1+\xi_j)]}.
$$

Na fronti $\|\nabla\omega_v\|_2^2\le\|\nabla\omega\|_2^2\le C R_j^3/\nu^4$ pa $\log(b_j/l_j)\le C(1+j)$. Uzmimo $z=(f-\Lambda_j)_+e$ i komponente $G$ od $\{f>\Lambda_j/2\}$. Neka je $P_{z,G}=\int_G z\cdot(\omega_v\cdot\nabla)v$ i $D_G=\nu\int_G|\nabla\omega_v|^2$. Gotovo svuda na $G$ neka je $g_0=(f-\Lambda_j/2)_+$. Odsijecanje primatelja košta najviše $2\Lambda_j Z$.

Komponentu zovemo dobrom ako za neki dopušteni $b$ iz (12) na aktivnom dijelu vrijedi
$\|v-b\|_{3,G\cap\{f>\Lambda_j\}}\le\nu/(2\sqrt{S_0})$.
Dovoljno je testirati samo translaciju, ili prebrojivo mnogo probnih polja s navedenim poništenjem. Dobre komponente imaju $P_{z,G}-D_G\le0$ po §6. Označimo ostale s $\mathcal G_j$.

Na preostalim komponentama koristimo kernel (8) za $P_{z,G}$ s težinom primatelja $f(f-\Lambda_j)_+$ umjesto $f^2$. Neka je $a(x)$ unutarnji potpisani integral samo za
$$
 l_j\le |x-y|<b_j,\qquad f(y)>\tau_j,\qquad |g(x,y)|>a_j\sqrt{|x-y|}.
$$
Ukupna apsolutna pogreška na svim preostalim komponentama je $\le C Z\Lambda_j$. Za preciznost, daleki dio je $\le C X\sqrt X b_j^{-3/2}\le C Z\Lambda_j$ i slabi donor košta $C X\tau_j(1+j)$. Za sitni i kutno slabi dio u dokazu §4 treba zadržati faktor stvarnog $Z$ i kad je $Z/R_j$ maleno. Na fronti $R_j\le Z\le2R_j$, pa su dovoljni redom $C D_v/(1+\xi_j)$ i $C a_j X\sqrt{D_v/\nu}$. Kontrola je neovisna o broju komponenti i ne zahtijeva da su donor i primatelj u istoj komponenti.

Definirajmo $p_0=f(f-\Lambda_j)_+/g_0^2$ gdje je $g_0>0$ i nula drugdje. Vrijedi $0\le p_0\le1$. Za kocke stranice $\sqrt{\nu/\Lambda_j}$ uzmimo $\lambda_Q^\#$ iz §5 za potencijal $V^\#=p_0a-\nu|\nabla e|^2$. Za svaku preostalu komponentu neka je

$$
 T_{GQ}=\int_{G\cap Q}\left[f(f-\Lambda_j)_+a-\nu|\nabla\omega_v|^2\right].
$$

Ključan je niži prag. Nulta ekstenzija $1_G g_0$ je u $H^1$, dok $1_G f$ općenito nije. Zbog $|\nabla\omega_v|^2\ge|\nabla g_0|^2+g_0^2|\nabla e|^2$ na $G$ imamo
$$
 T_{GQ}\le\lambda_Q^\#\int_{Q\cap G}g_0^2.
$$
Stoga kocke s $\lambda_Q^\#\le\Lambda_j$ nose ukupno najviše $2Z\Lambda_j$ odozgo. **Nema oduzimanja dvije viskoznosti.** Dobre komponente koristile su samo $D_G$ na svom području. Na ostalima udjeli $D_G$ podijeljeni su disjunktno po kockama.

### 8.3. Potpisana cijena koja još nedostaje

Na $\Theta_j$ stavimo
$$
 \mathcal T_j=\sum_{G\in\mathcal G_j,\ Q:\lambda_Q^\#>\Lambda_j}T_{GQ}.
$$
Za pohranu svakog minusa neka je $\mathcal N_j$ zbroj sljedećih nenegativnih veličina

* difuzije izvan svih $G$,
* $D_G-P_{z,G}$ na dobrim komponentama,
* $(-T_{GQ})_+$ na preostalim komponentama u kockama s $\lambda_Q^\#\le\Lambda_j$.

Tada $|Q_v-(\mathcal T_j-\mathcal N_j)|\le C R_j Z$. To slijedi iz dviju apsolutnih pogrešaka odsijecanja i ograde na zbroj **pozitivnih** dijelova u jeftinim kockama. Zajedno s (17) dobivamo

$$
 \boxed{\quad \sum_{j<n}\left|1-\frac1{R_j}
 \int_{\Theta_j}(\mathcal T_j-\mathcal N_j)\,ds\right|
 \le C\sum_{j<n}m_j
 = C\frac{E(a)-E(t_n)}{2\nu}.\quad}                      \tag{18}
$$

Na svakom prefiksu, uključujući posljednji nedovršeni interval, iz istih točkastih ocjena na fronti vrijedi
$$
 \left|W_H-\sum_j\int_{\Theta_j\cap[a,t]}
 \frac{\mathcal T_j-\mathcal N_j}{B}\,ds\right|
 \le |B_H|+\mathscr L+C\frac{E(a)-E(t)}{2\nu}.             \tag{19}
$$

Za (19) uspoređuje se stvarni $Y$ s ostatkom točku po točku na $\mathcal F$, uz $B\ge R_j$. Ne zamjenjuje se nazivnik u potpisanom integralu samo na temelju (18). Pohrana $H$ u (19) može biti iz bilo kojeg reza koji zadovoljava (3), a pomoćno polje $v$ u $\mathcal T_j$ ostaje ono iz (15).

**Preostala dovoljna lema.** Bilo bi dovoljno za neograničen niz $n$ dokazati težinsku gornju ogradu s $c<1$ za integral u (19). Druga, finija mogućnost jest na bilo kojem skupu indeksa dokazati
$$
 \frac1{R_j}\int_{\Theta_j}(\mathcal T_j-\mathcal N_j)\,ds\le 1-\epsilon_j,
 \qquad \epsilon_j\ge0,\quad\sum_j\epsilon_j=\infty .
$$
To bi već proturječilo (18), čak ako $\epsilon_j\to0$. Traženje istoga samo za $\mathcal T_j$ je dovoljan, jači zahtjev. Ako je presjek u $\mathcal T_j$ prazan na beskonačno mnogo cijelih rekorda, ta je podklasa isključena. Ostaje moguća selidba među potpuno različitim komponentama, kockama, parovima i pojasevima. Nije dokazana uniformna nestašica na toj preostaloj klasi.

## 9. CORE kontratest — zašto trenutna energetska ograda ne dostaje

Na torusu uzmimo $U=(\sin y,0,\sin x-\sin(x+y))$. Tada je $\operatorname{div}U=0$, a prostorni prosjeci su
$\langle-\Delta U,-(U\cdot\nabla)U\rangle=1/4$ i $\langle|\Delta U|^2\rangle=3$. Jedini aktivni konvektivni član je treća komponenta $\sin y(\cos x-\cos(x+y))$. Na $\mathbb R^3$ uzmimo
$$
 u_0=M\,\operatorname{curl}\left[\chi(x/R_*)\,(0,-\cos x+\cos(x+y),-\cos y)\right],
$$
gdje je prvi $x$ u $\chi$ prostorni vektor, a $\chi\ge0$ glatka, kompaktno podržana, nije nula. Vodeći koeficijent $Y(0)/R_*^3$ je $M^3\int\chi^3/4-3\nu M^2\int\chi^2+o(1)$ po periodičkom usrednjavanju. Članovi s derivacijom omotača imaju barem jedan faktor $R_*^{-1}$. Biramo dovoljno velik $M$ pa $R_*$. To je stvarni glatki solenoidalni početni podatak s pozitivnim rastom na kratkom intervalu.

Za jedno takvo rješenje i njegovo NS skaliranje $u_s(t,x)=s u(s^2t,sx)$, $Z_s=sZ(s^2t)$, $Y_s=s^3Y(s^2t)$. Na odgovarajućem rastućem intervalu $[0,t_1/s^2]$ od početka je $L_s=L(t_1)>0$ fiksan, dok je $\int Z_s\,dt=s^{-1}\int_0^{t_1}Z\,dt$. Za fiksni visoki rez nedostajući niski udio je najviše $K^2 E_s(0)/Z_s(0)=O(s^{-2})$ kroz cijelu frontu, pa i rub u (1) odstupa od ukupnog za $O(s^{-2})$. Slijedi $W_{H,s}\to L(t_1)$.

**OPOVRGNUTA jača pomoćna tvrdnja.** Ni $W_H\le c L+C\int Z\,dt$ s $c<1$ i univerzalnim $C$ ne vrijedi na svim takvim kratkim prefiksima. To ne pobija cilj s aditivnom konstantom ovisnom o početnim podacima. Različita skaliranja nisu beskonačni povratci jedne putanje. [Računska provjera predznaka i presjeka](absolute_record/core_check.py).

## 10. Granica dokaza

**DOKAZANO** su identiteti, procjene za izuzete dijelove (6)–(9), nužnosti (10)–(11), kvadrat (13) i zajednički uvjeti (18)–(19) s navedenim dovoljnim podklasama. **UVJETNO** je isključenje svih zapreka ako jedan od dovoljnih testova prolazi za sve putanje. **OTVORENO** ostaje ograničiti ponovnu izgradnju potpisanog rada $\mathcal T_j-\mathcal N_j$ iz §8.3. Varijanca u (13) i prostorno-spektralni presjek u (18) daju različite testove istog izvora.

**NUMERIČKI** se u [NEMESIS-u](absolute_record/README.md) zasebno provjeravaju (1), (4) i (5) za konačne diskretne podatke. Periodički MAC test ne potvrđuje R³ procjene. Nema nove rezerve. ¾D₃ ostaje netaknuto.
