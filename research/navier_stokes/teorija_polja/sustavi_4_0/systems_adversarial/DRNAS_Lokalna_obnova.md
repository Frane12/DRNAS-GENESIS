# DRNAS · Može li se isti lokalni izvor tlaka ponavljati pri smanjivanju skale?

**31. prosinca 2026. · prijedlog za neovisnu CORE provjeru · grana A**

**Zaključak.** Na području koje daje pozitivan rad izvornog prstena može se isključiti lokalno zamrzavanje punog Poissonova izvora u varijablama sličnosti, uključujući približan povratak nakon dovoljno malog, fiksnog pomaka u logaritamskom vremenu u smislu (11). Na prethodnom prozoru dobiva se i donja ograda za potpisanu korelaciju promjene izvora s promjenjivim povratnim odgovorom. To ostavlja mogućnost trajne promjene profila i povrataka na većim razmacima. **A i B ostaju otvorene. GLOBAL REGULARITY — OPEN. Rezerva ¾D₃ ostaje netaknuta.**

Polazište je [analitički izvod na e4098b6e](https://github.com/Frane12/DRNAS-GENESIS/commit/e4098b6ee3166f7e9d12509abc283c7b84168341), posebno (M), (P), (R), (S) i §5, u [presjeku 55a1a79b](https://github.com/Frane12/DRNAS-GENESIS/tree/55a1a79ba46b24ea7f65b8e58022cbdb3a630742/research/navier_stokes/teorija_polja/sustavi_4_0/systems_adversarial). Ovdje se preuzima postojanje pozitivnog prstena iz tog izvoda. Rezultati u §§2–5 trebaju samo dinamičke ograde iz §1 i dovoljno velik puni izvor u jednoj točki. Ne zahtijevaju prolaz izvornog adjungiranog problema kroz limes.

## 1. Isti fluid i dva izbora mjerila

Na glatkom prefiksu neforsirane 3DNS na $\mathbb R^3$ neka je $T$ hipotetsko prvo singularno vrijeme, $Z=\|\nabla u\|_2^2/2$, $R_{j+1}=2R_j$, $t_j$ prvi doseg i $m_j=\int_{t_j}^{t_{j+1}} Z\,dt$. Pretpostavka grane A glasi $R_j m_j/\nu^3\le M$. Na pojedinom intervalu vrijedi $c_M R_j\le Z\le2R_j$. Donja ograda slijedi integracijom $Z'/Z^2\le C Z/\nu^3$ do idućeg dosega. Iz istog zakona rasta i gornje ograde za $m_j$ slijedi

$$
t_{j+1}-t_j\asymp_M \nu^3/R_j^2,\qquad
T-t\asymp_M\nu^3/R_j^2\quad(t_j\le t\le t_{j+1}).
\tag{1}
$$

Za drugu donju ogradu dovoljan je cijeli idući interval. Nijedan pad nije uklonjen. Uvedimo $h=T-t$, $s=-\log(h/h_0)$ uz fiksni $h_0>0$ i **fiksno fizičko središte** $x_0$ za cijeli promatrani prozor. Definiramo

$$
y=\frac{x-x_0}{\sqrt{\nu h}},\quad
V=\sqrt{h/\nu}\,u,\quad \Pi=\frac h\nu p,\quad
\Omega=\nabla_y\times V=h\omega,\quad
Q=-\Delta_y\Pi=h^2q,\qquad q=\operatorname{tr}[(\nabla_xu)^2].
$$

Tlak je kanonski, s $p=(-\Delta)^{-1}q$. Vremenski pomak $s\mapsto s-d$ znači $h\mapsto e^dh$ i $x-x_0\mapsto e^{d/2}(x-x_0)$ pri istom $y$. Za terminalni rekord $R_n$ i fiksni $L$, mjerilo $\sqrt{\nu h}$ na zadnjih $L$ intervala usporedivo je s $\nu^2/R_n$. Fiksno mnogo jedinica $s$ pokriva se fiksno mnogim rekordima, jer je svaki prirast $s(t_{j+1})-s(t_j)$ omeđen odozgo i odvojen od nule. Po potrebi se broj prethodnih rekorda poveća za fiksnu konstantu. Time se ne mijenjaju izvorni $L$, $D_j$ ni dobne granice u radu izvornog prstena.

Za sva dovoljno kasna $s$, uniformno po središtu, imamo

$$
 \|V\|_6+\|V\|_\infty+\|\nabla V\|_2+
 \|\nabla V\|_\infty+\|Q\|_1+\|Q\|_\infty+
 \|\Pi\|_3+\|\Pi\|_\infty\le C_M .
\tag{2}
$$

Doista $\|\nabla V\|_2^2=2Z\sqrt h/\nu^{3/2}$. Koristimo Soboljevljevu nejednakost, zaglađivanje na prethodnom prozoru duljine usporedive s $h$, $|q|\le|\nabla u|^2$, Newtonovu jezgru i Rieszove transformacije od $V\otimes V$. Konstante mogu uključiti fiksni regularni početak. Ne treba uniformna globalna $L^2$ norma za $V$.

**Detalj o derivacijama.** Za bilo koji kasni $t_0$ zamrznimo jedinice s $h_*=T-t_0$ i pišimo $\tau=(t-T)/h_*<0$, $\xi=(x-x_0)/\sqrt{\nu h_*}$, $v=\sqrt{h_*/\nu}\,u$ i $\pi=h_*p/\nu$. Na svakom kompaktu $\tau<0$ imamo uniformne ograde za sve potrebne $\nabla^k v$ u $L^2$ za $k\ge1$ i u $L^\infty$ za $k\ge0$. Na proširenom kompaktu kontrola $\dot H^1$ daje kontrolu $\int\|\nabla^2 v\|_2^2$ i potom točkastu $\dot H^2$ kao u (E). Više redove slijedi indukcijom iz testa derivirane jednadžbe, uz $\|\nabla v\|_\infty$ od lokalnog zaglađivanja ograničenog blagog rješenja, i izbor prethodnog čvora. Alternativno, lokalno zaglađivanje iz $L^6$ daje više $L^\infty$ ograde, a derivirani energetski test daje $L^2$ redove. Iz projicirane jednadžbe $v_\tau$ i $v_{\tau\tau}$ imaju kontrolirane potrebne nehomogene Soboljevljeve norme. Za $q_v=\operatorname{tr}[(\nabla v)^2]$ to daje $\partial_\tau^j q_v$ u $L^1\cap L^\infty$, $j\le2$, i isto za potrebne prostorne derivacije. Na $\pi$ primijenimo Newtonovu jezgru s derivacijama na izvoru. Prelaskom u $(y,s)$ slijedi

$$
 |\Pi_s|\le C(1+|y|),\qquad |\Pi_{ss}|\le C(1+|y|^2).
\tag{3}
$$

Ovo daje lokalnu glatku kompaktnost u fiksnim jedinicama i u varijablama sličnosti. Rep Newtonove jezgre izvan polumjera $A$ na fiksnom kompaktu kontrolira $C\|q_v\|_1/A$. Granični tlak ostaje kanonski. Blagi oblik slijedi iz Duhamelove formule na svakom kompaktnom vremenskom intervalu, uz integrabilnu $L^1$ normu gradijenta Oseenove jezgre reda $(t-r)^{-1/2}$ i uniformno ograničenu brzinu.

## 2. Što mora prethoditi svakoj jakoj lokalnoj točki

Neka je $s_b$ vrijeme događaja i $x_0$ njegovo središte. Pretpostavimo za fiksni $\eta>0$

$$
 |Q(0,s_b)|\ge\eta .
\tag{4}
$$

**Tvrdnja.** Postoje $A_0<\infty$, $\kappa>0$ i $s_0$ neovisni o kasnom događaju takvi da za **svako** $s_0\le s\le s_b$ vrijedi

$$
 \int_{|y|<A_0}|\Omega(y,s)|^2\,dy\ge\kappa .
\tag{5}
$$

Središte se za pojedini događaj drži na $x_0$ i unatrag. Nema pretpostavke da sve kasne točke moraju biti međusobno blizu na svojoj najfinijoj skali.

**Dokaz kontradikcijom.** U slučaju neuspjeha izaberimo događaje i ranije presjeke $s_i\to\infty$, $s_{b,i}\ge s_i$, s integralom manjim od $1/i$ na kugli polumjera $i$. Zamrznimo jedinice u $s_i$ kao u §1. Raniji presjek je $\tau=-1$, događaj je u $\tau=-\lambda_i$ s $\lambda_i=\exp(s_i-s_{b,i})\in(0,1]$. Lokalni limes na $\tau<0$ ima u $-1$ nultu vrtložnost, nultu divergenciju i pripada $L^6(\mathbb R^3)$. Harmonijski vektor u $L^6$ je nula. Jedinstvenost ograničene blage evolucije na svakom $[-1,-\epsilon]$ daje $v=0$ od $-1$ do $0$ bez uključivanja krajnje točke. Kanonski tlak također je nula.

Ako $\lambda_i$ ostaje odvojen od nule, lokalna glatka konvergencija proturječi (4). Preostaje $\lambda_i\to0$. Na $B_1$ iz (2) u zamrznutim jedinicama slijedi

$$
 \int_{B_1} (|v_i(\tau)|^3+|\pi_i(\tau)|^{3/2})
 \le C\big(\|v_i(\tau)\|_6^3+\|\pi_i(\tau)\|_3^{3/2}\big)
 \le C|\tau|^{-3/4}.
$$

Eksponent je integrabilan. Dominirana konvergencija daje mali ukupni integral na $B_1\times(-1,0)$. Primijenimo lokalni $\epsilon$-kriterij Caffarellija, Kohna i Nirenberga u obliku s $L^3$ i $L^{3/2}$ na cilindru polumjera $1/2$ s vrhom u $-\lambda_i/2$. Za veliki $i$ cilindar je unutar glatkog prefiksa i manji cilindar sadrži vrijeme $-\lambda_i$. Dobivamo uniformno ograničenu brzinu oko ishodišta u tom trenutku.

S druge strane, u vlastitim jedinicama događaja $|\nabla V(0)|\ge\sqrt\eta$ i $\|\nabla^2V\|_\infty\le C$. Duž kratkog segmenta u smjeru dovoljno velike komponente gradijenta brzina zato negdje ima modul $\ge c_\eta$. U ranijim jedinicama to daje točku na udaljenosti $\le C_\eta\sqrt{\lambda_i}$ s brzinom $\ge c_\eta/\sqrt{\lambda_i}$. To je proturječje. Dokaz ne koristi regularnost u $T$. $\square$

**Prostorna posljedica.** U bilo kojem kasnom času $s$ uzmimo skup svih fizičkih središta događaja (4) koji tek slijede. Disjunktne kugle polumjera $A_0\sqrt{\nu h(s)}$ oko tih središta svaka zahtijevaju barem $\kappa$ iz iste ukupne normalizirane enstrofije $\|\Omega(s)\|_2^2\le C$. Zato cijeli skup pokriva najviše $\lfloor C/\kappa\rfloor$ kugli dvostrukog polumjera iz maksimalne disjunktne familije. Broj je neovisan o broju budućih rekorda. Ovo ograničava seljenje aktivnih mjesta. Ne određuje jedinstvenu putanju središta.

**Jedno središte za cijeli rep.** Ako događaja ima proizvoljno kasno, njihova središta imaju barem jednu točku gomilanja $x_*$ zbog prethodnog pokrivanja na jednoj fiksnoj ranijoj skali. Različitih točaka gomilanja pri $s_b\to\infty$ ima najviše $\lfloor C/\kappa\rfloor$, jer polumjeri pokrivanja teže nuli. Za svako fiksno $s\ge s_0$ pustimo središta kasnijih događaja prema istom $x_*$. Neprekidnost lokalnog integrala po prostornom pomaku prenosi (5) na $x_*$ za svako takvo $s$. U regularnoj okolini $(x_*,T)$ ta bi lijeva strana išla u nulu jer je $\Omega=h\omega$. Dakle $x_*$ mora biti singularna točka. Na tom se fiksnom središtu zaključci (7)–(11) i (14)–(15) primjenjuju na cijelom dovoljno kasnom repu. Ovo ne tvrdi da je svaka izvorna točka preklopa unutar $O(\sqrt{\nu h})$ od $x_*$ u vlastitom trenutku.

## 3. Potpisana cijena promjene tlaka

Uvedimo $b=V+y/2$, $\mathcal L_s=-\Delta_y+b\cdot\nabla_y$ te Bernoullijevu funkciju $\mathcal B=\Pi+|V|^2/2+y\cdot V/2$. Ona je različita od polja $B$ u izvornom radu. Iz

$$
 (\partial_s+\mathcal L_s)V=-V/2-\nabla\Pi
$$

slijedi

$$
 \boxed{(\partial_s+\mathcal L_s)\mathcal B
       =\partial_s\Pi-|\Omega|^2.}
\tag{6}
$$

U računu za $|V|^2/2$ ostaju $-|V|^2/2-V\cdot\nabla\Pi-|\nabla V|^2$. Za $y\cdot V/2$ ostaju $|V|^2/2-y\cdot\nabla\Pi/2-\operatorname{div} V$. Tlačni dio dodaje $\Pi_s+Q+b\cdot\nabla\Pi$. Koristi se $\operatorname{div} V=0$ i $Q-|\nabla V|^2=-|\Omega|^2$. To je vremenski oblik Bernoullijeve jednadžbe, usp. Pineau–Vicol (7.7) za $\alpha=0$. Račun ne rabi periodičnost.

Na bilo kojem $I=[a,b_1]\subset[s_0,s_b]$ duljine $H=b_1-a$ uzmimo **jednu** povratnu težinu

$$
 \partial_s\rho=\mathcal L_s^*\rho=-\Delta\rho-\nabla\cdot[(V+y/2)\rho],
 \qquad \rho(b_1,y)=(4\pi)^{-3/2} e^{-|y|^2/4}.
$$

Ovo je pomoćna skalarna jednadžba sa stvarnim driftom. U obratnom vremenu $\theta=b_1-s$ to je Fokker–Planckova jednadžba s driftom $-y/2-V$. Slijedi $\rho\ge0$, $\int\rho=1$ i za $m_2=\int |y|^2\rho$ vrijedi $d m_2/d\theta=6-m_2-2\int y\cdot V\rho\le C-m_2/2$.

Na svakoj fiksnoj kugli $B_{A_0}$ postoji pozitivna donja ograda $\rho\ge c(A_0,M)$ za $\theta\ge1$, uniformno po $H$. Za detalj promatrajmo zadnju jedinicu obrnutog vremena. Na njezinu početku barem je pola mase u jednoj fiksnoj kugli po drugom momentu. Na toj jedinici transformacija difuzije $Y_\sigma\mapsto e^{\sigma/2}Y_\sigma$, $0\le\sigma\le1$, uklanja linearni drift. Ostaju uniformno eliptična difuzija i ograničeni drift. Gaussova donja ograda prijelazne jezgre na paru fiksnih kugli daje tvrdnju. Isto slijedi kompaktnošću na zadnjoj jedinici, očuvanjem mase zbog momenta i jakim principom maksimuma. Nema pretpostavke o kontrakciji matričnog propagatora.

Iz (6) uz točan predznak adjungiranja slijedi

$$
 \begin{aligned}
 \int_I\langle \rho,\Pi_s\rangle ds
 &=\int_I\langle\rho,|\Omega|^2\rangle ds
     +[\langle\rho,\mathcal B\rangle]_{a}^{b_1}\\
 &\ge c_0 H-C_0 .
 \end{aligned}
\tag{7}
$$

Granični član je ograničen jer $|\mathcal B|\le C(1+|y|)$. Za prostornu parcijalnu integraciju može se najprije upotrijebiti glatki rez na kugli polumjera $A$ i zatim $A\to\infty$ uz drugi moment. U donjoj ogradi (5) koristi se na svemu osim najviše jedne završne jedinice. To je jedan identitet, bez zbrajanja s radom izvornog prstena.

### 3.1. Konačan pomak, poništenje vremenskog srednjaka i isti predznak salda

Za $d>0$ definirajmo $D_d f(s)=[f(s)-f(s-d)]/d$, a $D_0f=f_s$. Srednjak je $\bar\rho_I(y)=H^{-1}\int_I\rho(y,s)\,ds$ i $\rho^\circ=\rho-\bar\rho_I$. Po (3) i momentu, pogreška zamjene $\Pi_s$ s $D_d\Pi$ u (7) je $\le C dH$ za $d\le1$. Pri oduzimanju srednjaka gubi se najviše $2\sup|\Pi|$ jer za $d>0$

$$
 \int_I D_d\Pi(s)\,ds=
 \frac1d\left[\int_{b_1-d}^{b_1}\Pi(s)\,ds-\int_{a-d}^a\Pi(s)\,ds\right].
$$

Za $d=0$ ostaje razlika rubova. Odaberimo $H_0$ dovoljno velik, zatim $0<d_*\le1$ dovoljno malen. Na svim takvim kasnim prozorima, $H\ge H_0$, $a-d_*\ge s_0$, za sve $0\le d\le d_*$ istodobno vrijedi

$$
 \boxed{\mathcal J_d(I)=\int_I\langle \rho^\circ(s),D_d\Pi(s)\rangle ds\ \ge c_1 H.}
\tag{8}
$$

Za $d>0$ istovjetno je

$$
 \mathcal J_d(I)=\int_I
 \langle D_d Q(s),(-\Delta_y)^{-1}\rho^\circ(s)\rangle ds .
\tag{9}
$$

Time su uklonjeni vremenski stalni dio izvora i vremenski stalni dio težine. Pozitivan predznak odnosi se na integral s promjenjivom težinom. Ne slijedi točkasta pozitivnost $Q_s$ ili $\Pi_s$. Jedan povratak točno na kraju prozora također je dopušten.

### 3.2. Konačna obitelj prstenova i područje ograničenog polumjera

Za ovaj korak fiksirajmo jedan $d\in(0,d_*]$. Neka je $\Delta_m^y$ ista vrsta glatke dijadske razlike u koordinati $y$. Na prstenu $K=2^m$ jezgra $\Delta_m^y(-\Delta_y)^{-1}$ ima $L^\infty$ normu $\le CK$ i $L^1$ normu $\le CK^{-2}$. Budući da $\|\rho^\circ\|_1\le2$ i $\|D_d Q\|_1+\|D_d Q\|_\infty\le C/d$, apsolutni doprinos prstenova ispod $\epsilon$ i iznad $N$ zajedno je najviše $CH(\epsilon+N^{-2})/d$. Na konačnom pojasu odziv

$$
 K_{m,I}(s)=\Delta_m^y(-\Delta_y)^{-1}\rho^\circ(s)
$$

je malen uniformno izvan dovoljno velike kugle. Doista, za $|y|>A$ razdijelimo konvoluciju na $|z|\le A/2$ i komplement. Prvi dio kontrolira Schwartzov rep jezgre prstena, drugi je $O_m(A^{-2})$ po drugom momentu. Slijedi za fiksnu konačnu familiju $\mathcal F$ i fiksni $A_1$ neovisne o kasnom prozoru

$$
 \boxed{\sum_{m\in\mathcal F}\int_I\int_{|y|\le A_1}
        D_d Q(y,s)\, K_{m,I}(y,s)\,dy\,ds \ge c_2 H .}
\tag{10}
$$

Po želji se glatkim rezom obaju ulaznih polja brzine u $Q$ može zadržati konačan relativni pojas. Greška za $\nabla V$ u $L^\infty$ je $\le C(\epsilon_1^{3/2}+N_1^{-1})$ po Bernsteinovoj ocjeni na niskom dijelu i kontroli $\nabla^2V$ na visokom dijelu. Za $D_dQ$ treba uključiti faktor $2/d$ prije izbora granica. Oba vremena u razlici ostaju.

**Smisao (10).** Bilo bi dovoljno dobiti na zajedničkom podnizu aktivnih prozora gornju ogradu $o(H)$ za zbroj pozitivnih dijelova pojedinačnih integrala iz (10). Može se uzeti $H=H_0$ fiksno. Ovi su prstenovi fiksni u $y$, pa se njihova fizička skala kontinuirano mijenja. Izvorni prsten $\Delta_m(R_n)$ fiksan je u fizičkoj frekvenciji tijekom bloka. Oznake $m$ u dvama testovima ne moraju se poklapati. Težina $K_{m,I}$ dobivena je iz (6) i nije identificirana s izvornim $S_m$. Dva rada služe kao odvojeni nužni uvjeti za istu evoluciju.

## 4. Promjena je nužna i unutar izvornog pozitivnog preklopa

Sada povezujemo test s početnim pitanjem. Odaberimo bilo koji otvoreni cilindar $\mathcal C=B_r(y_c)\times(-\ell_2,-\ell_1)$ u koordinatama $(y,s-s_b)$, $0\le \ell_1<\ell_2<\infty$, $r>0$, svi parametri fiksni. Za sva dovoljno kasna središta iz (4) tvrdim

$$
 \boxed{\inf_{0\le d\le d_*}
 \int_{\mathcal C}|D_d Q(y,s_b+\sigma)|^2\,dy\,d\sigma
 \ge c_{\mathcal C,\eta}>0.}
\tag{11}
$$

Konstanta je egzistencijalna i može biti vrlo mala. U (11) isti $d$ vrijedi za cijeli cilindar. Rezultat se odnosi na profil na otvorenom vremenskom intervalu. Ne zahtijeva razliku u svakoj pojedinoj točki niti isključuje jednakost dvaju izoliranih presjeka.

**Dokaz.** Kad bi lijeva strana išla u nulu po kasnim događajima, uzmimo $d_i\to d\in[0,d_*]$ i lokalno glatki limes u zamrznutim jedinicama događaja, s $\tau=-1$ u događaju i $\tau=0$ u $T$. Na svakom kompaktu $\tau<0$ postoje ograde iz §1. U varijablama sličnosti granični profil postoji na cijeloj osi $\sigma\in\mathbb R$. Za svako $\sigma\le0$ nosi donju ogradu (5) na istoj kugli. Zato se (6)–(8) mogu ponovno izvesti za njega na svakom dovoljno dugom intervalu prije nule. Ne uzima se slabi limes izvornih vremenskih selektora.

Lokalna glatka konvergencija i integralni oblik konačne razlike daju $D_d Q=0$ na $\mathcal C$ i kad $d_i\to0$. Za $d>0$ to je $Q(y,\sigma)=Q(y,\sigma-d)$. Za $d=0$ imamo $Q_\sigma=0$ na cilindru, pa za bilo koji dovoljno mali $d'\in(0,d_*]$ ista jednakost s $d'$ vrijedi na užem otvorenom cilindru. U nastavku neka je $d'>0$ jedan tako dobiven pomak, uz $d'=d$ u prvom slučaju.

Za svaki $\sigma$ iz tog intervala, prostorna analitičnost blage 3DNS brzine daje jednakost za sve $y\in\mathbb R^3$. U zamrznutim jedinicama to znači

$$
 q_v(\xi,\tau)= e^{2d'} q_v(e^{d'/2}\xi,e^{d'}\tau)
\tag{12}
$$

za sve $\xi$ i otvoreni interval $\tau<0$. Vremenska analitičnost ograničene blage brzine na unutrašnjosti svakog regularnog vremenskog odsječka daje analitičnost $q_v=\partial_i\partial_j(v_i v_j)$ u vremenu nakon testiranja bilo kojom fiksnom glatkom prostornom funkcijom kompaktne potpore. Derivacije ovdje padaju na test, a vremenske ograde su uniformne u prostoru. Isto vrijedi za desnu stranu (12) s fiksnom dilatacijom. Jedinstvenost analitičkog nastavka na povezanom intervalu $\tau<0$ daje (12) svugdje. Time izbjegavamo pretpostavku da je proizvoljan vremenski selektor analitičan.

Sada je $D_{d'} Q=0$ globalno. Kanonski tlak zadovoljava $-\Delta_y\Pi=Q$, $\Pi\in L^3$, pa i $D_{d'}\Pi=0$ jer harmonijska razlika u $L^3$ iščezava. To proturječi (8) za granični profil i dokazuje (11). $\square$

### 4.1. Izbor cilindra iz originalnog rada

Po (M) iz polazišta, na pozitivnom prstenu koristimo izravno puni $q$ i $S_m=-\Delta_m(R_n)\operatorname{tr}W_J$. Ocjene $\|q\|_1,\|q\|_\infty$ i $\|S_m\|_1,\|S_m\|_\infty$ u normaliziranim jedinicama omogućuju izbor unutarnje točke gdje su oba modula odvojena od nule, a predznaci jednaki. Mali rubovi vremena uklanjaju se po uniformnoj ogradi integranda nakon integracije po prostoru. U koordinatama sličnosti u toj točki je $|Q|\ge 2\eta$. Za fiksni $L$ dobivamo bezdimenzionalni odgovor $\Sigma_m=\nu^3 S_m/R_n$. U ovim koordinatama izvorni rad ima mjeru

$$
 q S_m\,dx\,dt
   =\frac{R_n\sqrt{h}}{\nu^{3/2}} Q\Sigma_m\,dy\,ds
$$

s pozitivnim faktorom ograničenim s obje strane.

Iz glatkih ograda za $Q$ i lokalne jednolike Lipschitzove ograde za filtrirani odgovor iz §5 polazišta slijedi manji cilindar fiksnih dimenzija neposredno prije te točke na kojem su $Q\Sigma_m\ge c>0$ i $|Q|\ge\eta$. Za vremensku ogradu odgovora u fiksnim jedinicama koristimo (C) polazišta. U razlici dvaju izvornih vremena $r,r'$ zajednički dio propagatora testiramo glatkom jezgrom prstena. Njegova promjena je $O(|r-r'|)$ po ogradi drifta i prvim dvjema derivacijama jezgre. Integracijske granice obnove i oba prevedena ruba izravnog člana mijenjaju domenu za duljinu $O(|r-r'|)$ po svakom od fiksno mnogo rekorda. Izvori su uniformno ograničeni u $L^1$. Selektore u vremenu primatelja ne deriviramo. Za najjednostavniju provjeru dopušten je i izbor $D_j=\Theta_j$ za sve $j$, za koji ostaje samo puna obnova.

Po potrebi proširimo konačni ulazni pojas tako da $Q_{\rm mid}$ i $Q$ imaju isti predznak na cilindru, po ocjeni za $\nabla V$ u §3.2. Za vrijeme cijelog ovog izbora fizičko središte $x_0$ ostaje ono prve odabrane točke. Vrijedi

$$
 \int_{\mathcal C}(Q\Sigma_m)_+\,|D_d Q|^2\,dy\,d\sigma\ge c'>0
 \quad (0\le d\le d_*).
\tag{13}
$$

Po lokalnoj gornjoj ogradi derivacija, za svaki fiksni $d$ postoji podskup pozitivne uniformne mjere na kojem je $|D_d Q|\ge c''$ i istodobno traje izvorni pozitivni preklop. Na njemu ostaje i zaključak (R)–(S) o budućem odgovoru. Dovoljno malim $d_*$ i daljnjim suženjem cilindra oba presjeka iz razlike mogu se držati unutar šireg pozitivnog preklopa. Tada se mijenja čak i iznos izvora istog predznaka. Podskup može ovisiti o $d$.

U izvornoj fizici derivacija za $d=0$ ima oblik

$$
 Q_s=h^2\left[h q_t-2q-\tfrac12(x-x_0)\cdot\nabla_xq\right].
$$

Za $A=\nabla_xu$ i $H_p=\nabla_x^2p$ vrijedi

$$
 q_t=-u\cdot\nabla q+\nu\Delta q-2\operatorname{tr}(A^3)
       -2\operatorname{tr}(AH_p)-2\nu\sum_k\operatorname{tr}((\partial_k A)^2).
$$

Usporedba je s mijenjanjem prirodne skale. Čista promjena amplitude $h^{-2}$ pri nepromijenjenom profilu ne može zadovoljiti (13). Ostaju svi članovi, uključujući stvarni tlak, prijenos, deformaciju i difuziju.

## 5. Povratci i granica dosega

Iz (11) za $d=0$ slijedi i nužna promjena smjera na duljim prozorima. Na bilo kojoj fiksnoj kugli $B_r$ oko ishodišta u koordinatama $y$, na svakom prethodnom jediničnom vremenskom odsječku dovoljno kasnom za kompaktnost, imamo

$$
 \int_{J}\int_{B_r}|Q_s|\,dy\,ds\ge c_r>0.
\tag{14}
$$

Za uniformnost kad se $J$ udaljava od događaja ponovi se dokaz (11) sa zamrznutim jedinicama na desnom kraju $J$. Sve ranije presjeke i dalje pokriva (5), što je jedina potrebna donja ograda u dokazu (8) za limes. Koristi se $\sup_{B_r}|Q_s|<\infty$ za prijelaz s kvadrata na modul.

Za kasni prozor $I$ duljine $H$ prije događaja stavimo $V_\pm(y)=\int_I(\pm Q_s(y,s))_+ds$. Tada

$$
 \int_{B_r}\min(V_+,V_-)\,dy
 =\tfrac12\int_{B_r}\left[\int_I|Q_s|\,ds-|Q(y,b_1)-Q(y,a)|\right]dy
 \ge c'_r H-C_r .
\tag{15}
$$

Prema tome, trajno monoton razvoj na svakoj koordinati $y$ unutar kugle otpada. Za dovoljno velik fiksni $H$ postoji skup $y$ pozitivne mjere s obje varijacije reda $H$, jer pojedinačno ne prelaze $C_rH$. To su iste koordinate u varijablama sličnosti, a ne ista materijalna čestica. Obrat smjera promjene $Q$ također ne znači prolaz $Q$ kroz nulu.

**Otvoreno.** Ne postoji ovdje gornja ograda koja bi proturječila (8), (10) ili (13). Brzo promjenjiv izvor može zadržati potreban potpis. Ne isključujemo period u $s$ veći od $d_*$, povratke u izoliranim presjecima, rotirajuće ili složenije profile. Nema univerzalnog brojčanog praga $d_*$. Prelazak iz (13) na tvrdnju o predznaku $D_dQ\,S_m$ bio bi neopravdan. U B nedostaju uniformne ograde (1) i (2).

**Sljedeći test za CORE.** Provjeriti (5) u slučaju $\lambda_i\to0$, predznak u (7) pri vremenu koje teče unatrag, oba ruba nakon uklanjanja $\bar\rho_I$, te analitički nastavak (12). Za daljnji napad mjeriti potpisanu korelaciju (10) uz isti $x_0$, $I$ i $d$ za sve prstenove. Ako se pokaže slabljenje samo neponderiranog srednjaka, član s $\rho^\circ$ i dalje je otvoren.

## 6. NEMESIS · reprodukcija i produžetak do prvog prijelaza

**Status REFINE.** Ponovljen je [izvorni pokus](https://github.com/Frane12/DRNAS-GENESIS/commit/34e3154f83c0f8969c81214d5a056284a99e1019) na četiri kontrole s istim rasporedom primatelja. Maksimalna apsolutna razlika svih uspoređenih brojeva prema spremljenom JSONL-u, izuzev vremena izvođenja, iznosila je $1{,}39\cdot10^{-17}$. Puna obnova na $D=[0,0{,}125]$ je negativna, direktni rad na $D'=[0{,}125,0{,}25]$ pozitivan. Potonji pripada toj konkretnoj podjeli.

**Novi pokus.** Za isti periodički šestmodni početak i $\nu=0{,}01$ pratio sam prvi numerički prijelaz $Z=42$ do $84$. Rez $N$ ograničava svaku komponentu valnog vektora. Mreža ima $M_{\rm FFT}>3N$ po osi da ne dođe do preslikavanja visokih modova u zadržane modove kvadratnog produkta ili u srednjak trostrukog produkta. RK4 razvija $u,w$ s istim tlakom i punim nelinearnim članom na Galerkinovu prostoru. Prijelaz računam kubnom Hermiteovom interpolacijom prvog koraka koji obuhvaća prag. Na svim spremljenim koracima $Z'>0$. Nema certificirane ograde između čvorova.

Za usporedbu na cijelom ranom rekordu odabrao sam sve primatelje do prijelaza $t_2^{\rm num}$, bez odvajanja selektora na kraju. Oznaka $t_2^{\rm num}$ u podacima označuje prvo udvostručenje. Nema dodavanja direktnog rada iz druge podjele. Ovdje je $\mathbb P$ solenoidalni projektor unutar mreže, $w(0)=0$, $B=\mathbb P w$, $L=-\Delta$, $H_\tau=e^{-\nu\tau L}$,

$$
 f=-\mathbb P[(w\cdot\nabla)B],\qquad
 e=-\mathbb P[(u\cdot\nabla)w]-f,\qquad
 B_t+\nu LB=f+e .
$$

Za $b=t_2^{\rm num}$ račun je

$$
 \mathcal R_b(f)=\frac1{42}\int_0^b ds\int_0^{b-s}
 DP(H_\tau B(s))[H_\tau f(s)]\,d\tau .
$$

Račun koristi stvarni $w$ iz RK4. To odgovara stupcu izvornog pokusa s izravnim izvorom iz RK4, odvojenom od rekonstrukcije vremenskom konvolucijom. Na $N=3,4$ i koraku $0{,}00625$ kod za kraći interval do $0{,}125$ reproducira taj izvorni broj unutar $10^{-14}$. Za $\mathcal R$ primijenjena je neovisna rotacijska formula $P(v)=\langle Lv,v\times\operatorname{curl}v\rangle$ s derivacijom sva tri faktora. Unutarnji integral koristi Gauss–Legendreovu kvadraturu. Vanjski integral u tablici koristi trapeze.

| Rez $N$ | Korak | Prijelaz | $\mathcal R_b(f)$ |
|---:|---:|---:|---:|
| 3 | 0,00625 | 0,31049049 | +0,00457488 |
| 4 | 0,00625 | 0,29698714 | −0,00074656 |
| 5 | 0,00625 | 0,29133999 | −0,00344139 |
| 7 | 0,00625 | 0,28605862 | −0,00796264 |
| 9 | 0,003125 | 0,28398712 | −0,01164246 |
| 12 | 0,003125 | 0,28277797 | −0,01668981 |
| 16 | 0,003125 | 0,28227720 | −0,02196100 |
| 20 | 0,003125 | 0,28213825 | −0,02535585 |

Na $N=9$ promjena koraka $0{,}00625\to0{,}003125\to0{,}0015625$ daje $-0{,}01162540$, $-0{,}01164246$, $-0{,}01164690$. Pomak mreže za $0{,}37$ uz povećanje broja čvorova unutarnje kvadrature od 5 na 8 mijenja rezultat pri prvom koraku za manje od $10^{-15}$. Na $N=16\to20$ pri istom koraku vrijeme prijelaza pada samo $0{,}0492\,\%$, dok iznos rada raste $15{,}46\,\%$. Čak je i na zadnjem rezu $k_{\max}=20\sqrt3\approx34{,}64$ prema dijagnostičkom $84/\nu^2=840\,000$. Periodička norma je prostorni srednjak. Ta usporedba ne prenosi konstante s $\mathbb R^3$ na torus.

### 6.1. Zašto negativna obnova dopušta rast

Budući da je $B(0)=0$, deriviranjem $P(H_{t-s}B(s))$ pri fiksnom $t$ i integracijom slijedi

$$
 \frac1{42}\int_0^b P(B(t))\,dt=\mathcal R_b(f)+\mathcal R_b(e).
$$

Odvojena Simpsonova provjera za $N=9$ i korak $0{,}003125$ dala je

| Veličina | Vrijednost |
|---|---:|
| $\mathcal R_b(f)$ | −0,01164836447 |
| $\mathcal R_b(e)$ | +0,06929041503 |
| Izravni $\int P(B)/42$ | +0,05764204005 |
| Apsolutni ostatak kubnog identiteta | $1{,}06\cdot10^{-8}$ ili manje |
| $\int P(u)/42$ | +1,03898408887 |
| $\nu\int \|Lu\|_2^2/42$ | 0,03898397798 |
| Apsolutno odstupanje punog salda od 1 | $1{,}11\cdot10^{-7}$ ili manje |

Na $N=12$ i koraku $0{,}00625$ ista provjera daje $-0{,}01670048$ i $+0{,}07718208$, uz odstupanje kubnog identiteta $2{,}94\cdot10^{-7}$ ili manje. Na prvom rekordu $e$ je još vrlo važan. Sumabilnost kasnijih normaliziranih pogrešaka ne daje njegovu malenost na početku. $P(B)$ ne smije se poistovjetiti s $Z'(u)$. Rezultati ne ispituju (8)–(15) jer simulacija nema poznato singularno vrijeme $T$. Brojevi ovdje opisuju konačne Galerkinove putanje.

## Izvori korištenih standardnih koraka

- [Albritton i Barker, On local Type I singularities of the Navier–Stokes equations and Liouville theorems](https://arxiv.org/pdf/1811.00502), osobito (2.14)–(2.15) za upotrijebljeni oblik lokalne $\epsilon$-regularnosti.
- [Pineau i Vicol, On rotated backwards self-similar solutions of the incompressible 3D Navier–Stokes equations](https://arxiv.org/pdf/2607.09619), §7.3, (7.7) za Bernoullijevu jednadžbu.
- [Aronson, Gaussian Estimates: A Brief History](https://arxiv.org/abs/1707.04620) za Gaussove ograde prijelazne jezgre.
- [Grujić i Kukavica, Space Analyticity for the Navier–Stokes and Related Equations with Initial Data in Lp](https://doi.org/10.1006/jfan.1997.3167) za prostornu analitičnost.
- [Dong i Zhang, Time analyticity for the heat equation and Navier-Stokes equations](https://arxiv.org/pdf/1907.01687), teorem 3.1 za vremensku analitičnost ograničenih blagih rješenja.

Zaključci (5) i (7)–(15) ovdje su izvedeni kao prijedlog za provjeru pod navedenim pretpostavkama. U repozitorij nisu unesene promjene.
